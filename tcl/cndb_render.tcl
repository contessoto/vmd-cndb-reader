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

# Keep the VMD mesh, track gradients, rounded joins and camera identical
# for local rendering and standalone scenes.
proc ::cndb::render::prepareScene {scene width height} {
    ::cndb::rgb::exportScene $scene
    roundTubes $scene
    fitScene $scene $width $height
}

# VMD writes viewport defaults into the scene. For a portable file, put
# the requested resolution and samples in the header. Auto Skylight is a
# command-line option, so include the exact invocation as a comment.
proc ::cndb::render::saveScene {path position width height skylight aa} {
    set name [file tail $path]
    try {
        ::close [file tempfile scene cndb.dat]
        prepareScene $scene $width $height
        set in [::open $scene rb]
        ::seek $in [expr {max(0,[file size $scene]-128)}] start
        if {![regexp {(^|\n)End_Scene\s*$} [read $in]]} {error "Incomplete Tachyon scene."}
        ::seek $in 0 start
        set out [file tempfile stage [file join [file dirname $path] .cndb.tmp]]
        fconfigure $out -translation binary
        puts $out "# CNDB trajectory position $position (zero-based)"
        puts $out "# tachyon $name -fullshade -auto_skylight [expr {double($skylight)}] -aasamples $aa -res $width $height -format TARGA -o [file rootname $name].tga"
        set header 0
        while {[gets $in line] >= 0} {
            if {[string match "#*" $line] && ![string match "# Requires Tachyon*" $line]} {continue}
            switch -- [lindex $line 0] {
                Resolution {set line "Resolution $width $height"; set header 1}
                Shader_Mode {set line "Shader_Mode Full"}
                Antialiasing {set line "  Antialiasing $aa"}
                End_Camera {break}
            }
            puts $out $line
        }
        if {!$header || [eof $in]} {error "Incomplete Tachyon camera."}
        puts $out $line
        fcopy $in $out
        ::close $out
        unset out
        file rename -- $stage $path
        unset stage
    } finally {
        if {[info exists in]} {catch {::close $in}}
        if {[info exists out]} {catch {::close $out}}
        if {[info exists stage]} {catch {file delete -- $stage}}
        if {[info exists scene]} {catch {file delete -- $scene}}
    }
}

proc ::cndb::render::start {path width height skylight aa callback {input ""}} {
    variable job
    if {$job ne ""} {error "A Tachyon render is already in progress."}
    validate $width $height $skylight $aa
    set dest [file normalize $path]
    set ext [string tolower [file extension $dest]]
    set formats {.png PPM .ppm PPM .tga TARGA .bmp BMP}
    if {![dict exists $formats $ext] || [file isdirectory $dest] ||
        ![file isdirectory [file dirname $dest]] || ![file writable [file dirname $dest]]} {
        error "Choose a TGA, BMP, PPM or PNG filename in a writable directory."
    }
    if {![llength $callback]} {error "A completion callback is required."}
    set binary [executable]
    set temporary {}
    try {
        # Combined output renders the exact file just saved. Never include
        # that file in cleanup, including on cancellation or renderer errors.
        if {$input eq ""} {
            ::close [file tempfile input cndb.dat]
            lappend temporary $input
            prepareScene $input $width $height
        } else {
            set input [file normalize $input]
        }
        # Only PNG needs conversion. Stage native images alongside the final
        # output for an atomic rename, including when exporting to a volume.
        set template [expr {$ext eq ".png" ? "cndb.ppm" : [file join [file dirname $dest] .cndb$ext]}]
        ::close [file tempfile raster $template]
        lappend temporary $raster

        # This Tachyon build truncates -o at whitespace. Pass just the
        # generated basename, restoring VMD's working directory immediately.
        # The macOS binary otherwise occupies every core for a long movie.
        set threads {}
        if {$::tcl_platform(os) eq "Darwin" &&
            ![catch {exec /usr/sbin/sysctl -n hw.physicalcpu} count] &&
            [string is integer -strict $count] && $count > 2} {
            set threads [list -numthreads [expr {max(2,int(0.75*$count))}]]
        }
        set command [list | $binary $input {*}$threads -fullshade -auto_skylight [expr {double($skylight)}] \
            -aasamples $aa -res $width $height -format [dict get $formats $ext] -o [file tail $raster] 2>@1]
        set previous [pwd]
        try {
            cd [file dirname $raster]
            set pipe [::open $command r]
        } finally {cd $previous}
        fconfigure $pipe -blocking 0 -translation binary
        set job [dict create pipe $pipe temporary $temporary raster $raster ext $ext dest $dest width $width height $height \
            callback $callback cancelled 0]
        fileevent $pipe readable [list ::cndb::render::drain $pipe]
    } on error {why opts} {
        set job {}
        if {[info exists pipe]} {catch {::close $pipe}}
        foreach file $temporary {catch {file delete -- $file}}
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
        set raster [dict get $job raster]
        set width [dict get $job width]
        set height [dict get $job height]
        if {[dict get $job ext] eq ".png"} {
            png $raster $dest $width $height
        } else {
            # The bundled Tachyon writes uncompressed 24-bit rasters.
            switch -- [dict get $job ext] {
                .tga {set size [expr {18 + 3*$width*$height}]}
                .bmp {set size [expr {54 + ((3*$width + 3)/4)*4*$height}]}
                .ppm {set size [expr {[string length "P6\n$width $height\n255\n"] + 3*$width*$height}]}
            }
            if {[file size $raster] != $size} {error "Incomplete Tachyon image."}
            file rename -force -- $raster $dest
        }
        set message $dest
        set ok 1
    } on error {why} {
        set message $why
    } finally {
        foreach file [dict get $job temporary] {catch {file delete -- $file}}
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
