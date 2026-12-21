# Export one frame at a time. Seek again only after the image or DAT is
# complete, so the VMD trajectory never accumulates frames.
namespace eval ::cndb::movie {
    variable job
    variable serial 0
}

proc ::cndb::movie::busy {} {
    variable job
    return [info exists job(id)]
}

# The active molecule changes frames before the first export. Other visible
# molecules join it when their RGB previews are swapped for native meshes.
proc ::cndb::movie::usingMesh {m} {
    variable job
    return [expr {[busy] && ([info exists job(mesh,$m)] ||
        ($job(mol) == $m && $job(phase) ne "restore"))}]
}

proc ::cndb::movie::encoder {} {
    set found [auto_execok ffmpeg]
    if {[llength $found] == 1} {return [file normalize [lindex $found 0]]}
    # Finder launches VMD with a minimal PATH.
    foreach path {/opt/homebrew/bin/ffmpeg /usr/local/bin/ffmpeg /usr/bin/ffmpeg} {
        if {[file isfile $path] && [file executable $path]} {return $path}
    }
    return ""
}

proc ::cndb::movie::start {folder first last stride fps width height sky aa makeMP4 progress done {datOnly 0} {keepDAT 0} {imageType PNG}} {
    variable job
    variable serial
    if {[busy]} {error "Another movie is already being rendered."}
    ::cndb::render::validate $width $height $sky $aa
    set m $::cndb::panel::molecule
    if {$m < 0 || $m ni [molinfo list]} {error "Open a chromosome first."}
    if {![file isdirectory $folder] || ![file writable $folder]} {
        error "Choose a writable folder for the movie."
    }
    foreach key {first last stride} {
        set value [string trim [set $key]]
        if {![regexp {^[0-9]+$} $value] || [scan $value %lld $key] != 1} {
            error "Enter whole numbers for first frame, last frame and stride."
        }
    }
    set maxFrame $::cndb::panel::last
    if {$first > $last || $last > $maxFrame || $stride < 1} {
        error "Select frames from 0 to $maxFrame in ascending order with a positive stride."
    }
    set ffmpeg ""
    if {!$datOnly} {
        if {$imageType ni {PNG TGA BMP PPM}} {error "Choose a supported image format."}
        if {$makeMP4} {
            set fps [string trim $fps]
            if {![regexp {^[0-9]+(\.[0-9]+)?$} $fps] || [scan $fps %f rate] != 1 ||
                $rate <= 0 || $rate >= Inf} {error "Enter a positive frame rate."}
            set ffmpeg [encoder]
            if {$ffmpeg eq ""} {error "FFmpeg is unavailable. Choose an image sequence instead."}
        }
    }
    set stamp [clock format [clock seconds] -format %Y%m%d-%H%M%S]
    set base [file join [file normalize $folder] CNDB-$stamp]
    set dir $base
    for {set n 2} {[file exists $dir]} {incr n} {set dir $base-$n}
    file mkdir $dir
    ::cndb::panel::stop
    if {$::cndb::panel::resident && [molinfo top] == $m} {animate pause}
    set original [dict get [::cndb::panel::currentStats] position]
    set id [incr serial]
    array set job [list id $id mol $m resident $::cndb::panel::resident original $original \
        dir $dir first $first stride $stride total [expr {1+($last-$first)/$stride}] count 0 \
        renderArgs [list $width $height $sky $aa] rate $fps ffmpeg $ffmpeg datOnly $datOnly \
        keepDAT [expr {$datOnly || $keepDAT}] scenes 0 imageType $imageType \
        progress $progress done $done phase seek cancelled 0]
    after 0 [list ::cndb::movie::advance $id]
    return $dir
}

proc ::cndb::movie::cancel {} {
    variable job
    if {![busy] || $job(cancelled) || $job(phase) eq "restore"} {return 0}
    set job(cancelled) 1
    switch -- $job(phase) {
        render {::cndb::render::cancel}
        encode {
            # Signal only our own FFmpeg process through its private stdin.
            catch {puts $job(pipe) q; flush $job(pipe)}
        }
    }
    return 1
}

proc ::cndb::movie::seek {index} {
    variable job
    if {$::cndb::panel::molecule != $job(mol) || $job(mol) ni [molinfo list]} {
        error "The active molecule changed during export."
    }
    ::cndb::panel::stop
    if {![::cndb::panel::seek $index] || $::cndb::panel::position != $index ||
        [dict get [::cndb::panel::currentStats] position] != $index} {
        error "Could not load frame $index. $::cndb::panel::status"
    }
    display update
    display update ui
}

proc ::cndb::movie::finish {ok message} {
    variable job
    set job(phase) restore
    if {[catch {
        if {$::cndb::panel::molecule == $job(mol)} {
            seek $job(original)
        } elseif {$job(resident)} {
            molinfo $job(mol) set frame $job(original)
        } else {
            ::cndb::frame $job(mol) $job(original)
        }
    } reason]} {
        set ok 0
        append message " Could not restore frame $job(original). $reason"
    }
    # Release each mesh before repainting, even on cancellation or errors.
    foreach key [array names job mesh,*] {
        unset job($key)
        if {[catch {::cndb::rgb::restoreMesh [lindex [split $key ,] 1]} reason]} {
            set ok 0
            append message " Could not restore NewTube colors. $reason"
        }
    }
    display update
    if {!$ok && [info exists job(partial)]} {catch {file delete -- $job(partial)}}
    set outputs {}
    if {!$job(datOnly)} {lappend outputs "$job(count) $job(imageType) frames"}
    if {$job(keepDAT)} {lappend outputs "$job(scenes) Tachyon .dat files"}
    append message " [join $outputs { and }] in $job(dir)"
    set callback $job(done)
    array unset job
    {*}$callback $ok $message
}

proc ::cndb::movie::advance {id} {
    variable job
    if {![busy] || $job(id) != $id} {return}
    if {$job(cancelled)} {finish 0 "Movie cancelled."; return}
    if {$job(count) == $job(total)} {
        if {$job(ffmpeg) eq ""} {
            finish 1 "Sequence complete."
        } elseif {[catch {encode $id} why]} {
            finish 0 $why
        }
        return
    }
    set job(phase) seek
    set job(index) [expr {$job(first) + $job(count)*$job(stride)}]
    set extension [expr {$job(datOnly) ? "dat" : [string tolower $job(imageType)]}]
    set job(path) [file join $job(dir) [format frame-%06d.%s $job(count) $extension]]
    if {[catch {
        set action [expr {$job(datOnly) ? "Writing DAT" : "Rendering"}]
        {*}$job(progress) "$action [expr {$job(count)+1}] of $job(total)  ·  Frame $job(index)"
        if {!$job(cancelled)} {seek $job(index)}
    } why]} {finish 0 $why; return}
    # Let VMD finish any coalesced UI updates before exporting its scene.
    after idle [list ::cndb::movie::capture $id]
}

proc ::cndb::movie::capture {id} {
    variable job
    if {![busy] || $job(id) != $id} {return}
    if {$job(cancelled)} {finish 0 "Movie cancelled."; return}
    if {[catch {
        if {$::cndb::panel::molecule != $job(mol) ||
            [dict get [::cndb::panel::currentStats] position] != $job(index)} {
            error "The selected molecule or frame changed during export."
        }
        set scene ""
        if {$job(keepDAT)} {
            set job(phase) write
            set scene [file rootname $job(path)].dat
            ::cndb::render::saveScene $scene $job(index) {*}$job(renderArgs)
            incr job(scenes)
        }
        if {$job(datOnly)} {
            incr job(count)
            after 0 [list ::cndb::movie::advance $id]
        } else {
            set job(phase) render
            ::cndb::render::start $job(path) {*}$job(renderArgs) [list ::cndb::movie::rendered $id] $scene
        }
    } why]} {finish 0 $why}
}

proc ::cndb::movie::rendered {id ok message} {
    variable job
    if {![busy] || $job(id) != $id} {return}
    set job(phase) seek
    if {$job(cancelled)} {finish 0 "Movie cancelled."; return}
    if {!$ok} {finish 0 $message; return}
    if {![file isfile $job(path)] || ![file size $job(path)]} {
        finish 0 "No $job(imageType) image was produced for frame $job(index)."
        return
    }
    incr job(count)
    after 0 [list ::cndb::movie::advance $id]
}

proc ::cndb::movie::encode {id} {
    variable job
    {*}$job(progress) "Encoding $job(count) frames at $job(rate) fps…"
    if {$job(cancelled)} {after 0 [list ::cndb::movie::advance $id]; return}
    set job(partial) [file join $job(dir) movie.partial.mp4]
    set pattern [file join [string map {% %%} $job(dir)] frame-%06d.[string tolower $job(imageType)]]
    # Only the MP4 is padded to even dimensions for H.264 compatibility.
    set argv [list $job(ffmpeg) -hide_banner -loglevel error -nostats -stdin -n \
        -framerate $job(rate) -start_number 0 -i $pattern -frames:v $job(count) \
        -vf {pad=ceil(iw/2)*2:ceil(ih/2)*2} -c:v libx264 -pix_fmt yuv420p \
        -crf 16 -movflags +faststart $job(partial)]
    set job(pipe) [open [list | {*}$argv 2>@1] r+]
    set job(phase) encode
    set job(log) ""
    fconfigure $job(pipe) -blocking 0 -buffering none
    fileevent $job(pipe) readable [list ::cndb::movie::encoded $id]
}

proc ::cndb::movie::encoded {id} {
    variable job
    if {![busy] || $job(id) != $id} {return}
    set pipe $job(pipe)
    if {[catch {
        append job(log) [read $pipe]
        set job(log) [string range $job(log) end-1500 end]
    } why]} {
        catch {close $pipe}
        finish 0 $why
        return
    }
    if {![eof $pipe]} {return}
    fileevent $pipe readable {}
    fconfigure $pipe -blocking 1
    set failed [catch {close $pipe} why]
    if {$job(cancelled)} {finish 0 "Movie cancelled."; return}
    if {$failed || ![file isfile $job(partial)] || ![file size $job(partial)]} {
        finish 0 "FFmpeg failed. $why [string trim $job(log)]"
        return
    }
    set movie [file join $job(dir) movie.mp4]
    if {[catch {file rename -- $job(partial) $movie} why]} {finish 0 $why; return}
    finish 1 "Saved $movie."
}
