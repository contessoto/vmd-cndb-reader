# Snapshot the current camera and representations, then ray trace off the UI
# thread. The bundled macOS Tachyon writes PPM but has no PNG encoder.
namespace eval ::cndb::render {
    variable job {}
}

proc ::cndb::render::validate {width height skylight aa} {
    foreach n [list $width $height] {
        if {![regexp {^[1-9][0-9]{0,4}$} $n] || $n < 16 || $n > 16384} {
            error "Use integer dimensions between 16 and 16384 pixels."
        }
    }
    if {$width * $height > 64000000} {error "Choose a resolution up to 64 megapixels."}
    if {![string is double -strict $skylight] || !($skylight >= 0 && $skylight <= 10)} {
        error "Use an Auto Skylight value between 0 and 10."
    }
    if {![regexp {^[1-9][0-9]{0,2}$} $aa] || $aa > 128} {
        error "Use 1 to 128 antialiasing samples."
    }
}

proc ::cndb::render::executable {} {
    set paths {}
    if {[info exists ::env(TACHYON_BIN)]} {lappend paths $::env(TACHYON_BIN)}
    if {[info exists ::env(VMDDIR)]} {
        lappend paths [file join $::env(VMDDIR) tachyon_[vmdinfo arch]]
    }
    foreach path $paths {
        if {[file isfile $path] && [file executable $path]} {return [file normalize $path]}
    }
    error "This VMD build does not include a usable Tachyon executable."
}

# Tachyon's -res preserves the vertical field of view. Expand it for narrow
# output so the horizontal edges of the original view are not clipped. Edit
# only the camera line in the temporary scene, never the displayed molecule.
proc ::cndb::render::fitScene {path width height} {
    set f [::open $path r+]
    try {
        fconfigure $f -translation binary
        set factor 1.0
        while {[gets $f line] >= 0} {
            if {[scan $line "Resolution %d %d" w h] == 2 && $w > 0 && $h > 0} {
                set factor [expr {min(1.0, double($width)*$h/($height*$w))}]
            }
            if {[regexp {^(\s*Zoom\s+)([0-9.]+)$} $line -> prefix zoom]} {
                if {$factor < 1} {
                    set value [format %.6f [expr {$zoom*$factor}]]
                    if {$value <= 0 || [string length $value] > [string length $zoom]} {
                        error "Cannot fit this camera to the requested resolution."
                    }
                    seek $f [expr {-[string length $zoom]-1}] current
                    puts -nonewline $f [format "%-*s" [string length $zoom] $value]
                }
                return
            }
            if {$line eq "End_Camera"} {break}
        }
        error "Tachyon did not export a usable VMD camera."
    } finally {::close $f}
}

proc ::cndb::render::chunk {out tag bytes} {
    puts -nonewline $out [binary format Ia*a*I [string length $bytes] $tag $bytes [zlib crc32 "$tag$bytes"]]
}

# Stream the bundled renderer's 8-bit RGB P6 raster through Tcl 8.6 zlib.
# The same code works in Tk and in text-mode VMD without extra packages.
proc ::cndb::render::png {ppm dest width height} {
    set in [::open $ppm rb]
    try {
        if {[gets $in] ne "P6" || [gets $in] ne "$width $height" || [gets $in] ne "255"} {
            error "Unexpected image size or pixel format from Tachyon."
        }
        set out [file tempfile stage [file join [file dirname $dest] .cndb.png]]
        fconfigure $out -translation binary
        puts -nonewline $out "\x89PNG\r\n\x1a\n"
        chunk $out IHDR [binary format IIccccc $width $height 8 2 0 0 0]
        set z [zlib stream compress -level 4]
        set stride [expr {3*$width}]
        for {set i 0} {$i < $height} {incr i} {
            set row [read $in $stride]
            if {[string length $row] != $stride} {error "Incomplete Tachyon image."}
            $z put "\x00$row"
            if {$i % 32 == 31} {
                set bytes [$z get]
                if {[string length $bytes]} {chunk $out IDAT $bytes}
            }
        }
        $z finalize
        chunk $out IDAT [$z get]
        chunk $out IEND ""
        ::close $out
        unset out
        if {[file isdirectory $dest]} {error "Choose a PNG file, not a directory."}
        file rename -force -- $stage $dest
        unset stage
    } finally {
        catch {::close $in}
        if {[info exists z]} {catch {$z close}}
        if {[info exists out]} {catch {::close $out}}
        if {[info exists stage]} {catch {file delete -- $stage}}
    }
}

proc ::cndb::render::start {path width height skylight aa callback} {
    variable job
    if {$job ne ""} {error "A Tachyon render is already in progress."}
    validate $width $height $skylight $aa
    set dest [file normalize $path]
    if {[string tolower [file extension $dest]] ne ".png" || [file isdirectory $dest] ||
        ![file isdirectory [file dirname $dest]] || ![file writable [file dirname $dest]]} {
        error "Choose a PNG filename in a writable directory."
    }
    if {![llength $callback]} {error "A completion callback is required."}
    set binary [executable]
    try {
        ::close [file tempfile scene cndb.dat]
        ::close [file tempfile ppm cndb.ppm]
        ::cndb::rgb::exportScene $scene
        roundTubes $scene
        fitScene $scene $width $height

        # This Tachyon build truncates -o at whitespace. Pass just the
        # generated basename, restoring VMD's working directory immediately.
        # The macOS binary otherwise occupies every core for a long movie.
        set threads {}
        if {$::tcl_platform(os) eq "Darwin" &&
            ![catch {exec /usr/sbin/sysctl -n hw.physicalcpu} count] &&
            [string is integer -strict $count] && $count > 2} {
            set threads [list -numthreads [expr {max(2,int(0.75*$count))}]]
        }
        set command [list | $binary $scene {*}$threads -fullshade -auto_skylight [expr {double($skylight)}] \
            -aasamples $aa -res $width $height -format PPM -o [file tail $ppm] 2>@1]
        set previous [pwd]
        try {
            cd [file dirname $ppm]
            set pipe [::open $command r]
        } finally {cd $previous}
        fconfigure $pipe -blocking 0 -translation binary
        set job [dict create pipe $pipe scene $scene ppm $ppm dest $dest width $width height $height \
            callback $callback cancelled 0]
        fileevent $pipe readable [list ::cndb::render::drain $pipe]
    } on error {why opts} {
        set job {}
        if {[info exists pipe]} {catch {::close $pipe}}
        if {[info exists scene]} {catch {file delete -- $scene}}
        if {[info exists ppm]} {catch {file delete -- $ppm}}
        return -options $opts $why
    }
}

proc ::cndb::render::drain {pipe} {
    variable job
    if {$job eq "" || $pipe ne [dict get $job pipe]} {return}
    if {![catch {read $pipe}] && ![eof $pipe]} {return}
    fileevent $pipe readable {}
    # Once the child has closed its output, collect its exit status.
    fconfigure $pipe -blocking 1
    set failed [catch {::close $pipe} reason]
    set callback [dict get $job callback]
    set dest [dict get $job dest]
    set ok 0
    try {
        if {[dict get $job cancelled]} {error "Render cancelled"}
        if {$failed} {error "Tachyon failed. $reason"}
        png [dict get $job ppm] $dest [dict get $job width] [dict get $job height]
        set message $dest
        set ok 1
    } on error {why} {
        set message $why
    } finally {
        catch {file delete -- [dict get $job scene] [dict get $job ppm]}
        set job {}
    }
    {*}$callback $ok $message
}

proc ::cndb::render::cancel {} {
    variable job
    if {$job eq "" || [dict get $job cancelled]} {return 0}
    dict set job cancelled 1
    if {$::tcl_platform(platform) eq "unix"} {
        catch {exec /bin/kill -TERM {*}[pid [dict get $job pipe]]}
    }
    return 1
}
