# VMD's bundled CNDB trajectory controls. The reader supplies ::cndb::*.
package provide cndb_panel 1.0

namespace eval ::cndb::panel {
    variable win .cndb_stream
    variable encodeQuery ""
    variable source ""
    variable inspected ""
    variable trajectory ""
    variable choices {}
    variable replica ""
    variable chromosome ""
    variable molecule -1
    variable resident 0
    variable owned 0
    variable openedSource ""
    variable syncPending ""
    variable known {}
    variable view All
    variable visible ""
    variable active "No trajectory open"
    variable status ""
    variable details ""
    variable position 0
    variable entry 0
    variable slider 0
    variable last 0
    variable limit ""
    variable key ""
    variable pending ""
    variable playing 0
    variable direction 1
    variable playFPS 10
    variable playMode Once
    variable reverse 0
    variable playFirst 0
    variable playLast 0
    variable rangeOwner -1
    variable mainPlayback 0
    variable suppressMain 0
    variable registered
    if {![info exists registered]} {set registered 0}
}

proc ::cndb::panel::register {} {
    variable registered
    if {$registered || ![info exists ::tk_version]} {return}
    if {[llength [info commands ::vmd_install_extension]]} {
        ::vmd_install_extension cndb_panel ::cndb::panel::show "Visualization/CNDB Trajectory" cndb_stream
        if {[llength [info commands ::vmd_install_default_extension]]} {
            # VMD's built-in File submenu is static. A direct action avoids
            # a duplicate File menu and opens this same window in one click.
            ::vmd_install_default_extension cndb_panel ::cndb::panel::show "CNDB" cndb_quick
        }
        set registered 1
    }
}

# Plugin scanning precedes the menu procedures in VMD's loadplugins.tcl.
if {[info exists ::tk_version]} {
    if {[llength [info commands ::vmd_install_extension]]} {
        ::cndb::panel::register
    } else {
        after idle ::cndb::panel::register
    }
}

proc ::cndb::panel::message {text {error 0}} {
    variable win
    variable status
    set status $text
    if {$error} {
        $win.body.status configure -foreground #b52c20
    } else {
        $win.body.status configure -foreground [ttk::style lookup TLabel -foreground]
    }
    update idletasks
}

proc ::cndb::panel::stop {} {
    variable pending
    variable playing
    variable mainPlayback
    variable suppressMain
    variable molecule
    variable win
    if {$pending ne ""} {after cancel $pending}
    set pending ""
    set wasPlaying $playing
    set playing 0
    if {$wasPlaying} {::cndb::rgb::restoreStill $molecule}
    if {$mainPlayback} {
        set mainPlayback 0
        if {$molecule >= 0 && [molinfo top] == $molecule} {
            # Release the main window's latched Play button at either end.
            set suppressMain 1
            try {animate pause} finally {set suppressMain 0}
        }
    }
    if {[winfo exists $win.body.nav.play]} {$win.body.nav.play configure -text Play}
}

# VMD Main emits these transport events even when a streamed molecule has
# only one resident timestep. Never evaluate a command from the log. The
# trace must return before touching VMD, fetching a frame or updating Tk.
proc ::cndb::panel::onTransport {args} {
    variable suppressMain
    variable molecule
    variable resident
    if {[regexp {^mol smoothrep ([0-9]+) ([0-9]+) ([0-9]+)$} $::vmd_logfile -> m rep r]} {
        after idle [list ::cndb::panel::averageChanged $m $rep $r]
        return
    }
    if {$suppressMain || $molecule < 0 || $::cndb::tools::busy} {return}
    switch -exact -- $::vmd_logfile {
        "animate forward" {set action forward}
        "animate reverse" {set action reverse}
        "animate pause"   {set action pause}
        "animate next"    {set action next}
        "animate prev"    {set action prev}
        "animate goto -1" {set action first}
        "animate goto -2" {set action last}
        default {return}
    }
    if {$resident && !$::cndb::panel::playing} {return}
    after 0 [list ::cndb::panel::transport $molecule $action]
}

proc ::cndb::panel::transport {m action} {
    variable molecule
    variable resident
    variable last
    variable position
    variable mainPlayback
    variable playing
    if {$m != $molecule || $::cndb::tools::busy || [molinfo top] != $m || $last < 1} {return}
    # Resident trajectories are advanced natively by VMD Main. Stop our
    # timer on takeover so the two transports cannot double-step.
    if {$resident} {
        if {$playing} {stop}
        return
    }
    if {![info exists ::cndb::streams($m)]} {return}
    # A new VMD command supersedes the previous direction. Do not emit
    # another pause while handling the user's own command.
    set mainPlayback 0
    stop
    switch -exact -- $action {
        forward {startPlaying 1 1}
        reverse {startPlaying -1 1}
        first   {seek 0}
        last    {seek $last}
        next    {seek [expr {min($last,$position+1)}]}
        prev    {seek [expr {max(0,$position-1)}]}
        pause   {return}
    }
}

if {[info exists ::tk_version]} {
    trace remove variable ::vmd_logfile write ::cndb::panel::onTransport
    trace add variable ::vmd_logfile write ::cndb::panel::onTransport
}

proc ::cndb::panel::sourceChanged {args} {
    variable win
    variable source
    variable inspected
    variable trajectory
    variable choices
    variable replica
    variable chromosome
    stop
    set inspected ""
    set trajectory ""
    set choices {}
    set replica ""
    set chromosome ""
    ::cndb::tools::page Source
    grid remove $win.body.pair $win.body.groups $win.body.open $win.body.label
    $win.body.label configure -text Trajectory
    $win.body.groups configure -values {} -state disabled
    $win.body.open state disabled
    $win.body.inspect state [expr {[string trim $source] eq "" ? "disabled" : "!disabled"}]
}

# Some files have a different set of chromosomes for each replica. Never
# synthesize a group name that the file does not actually contain.
proc ::cndb::panel::selectReplica {} {
    variable win
    variable choices
    variable replica
    variable chromosome
    set available [dict keys [dict get $choices $replica]]
    $win.body.pair.chr configure -values $available
    if {$chromosome ni $available} {set chromosome [lindex $available 0]}
    selectChromosome
}

proc ::cndb::panel::selectChromosome {} {
    variable choices
    variable replica
    variable chromosome
    variable trajectory
    set trajectory [dict get $choices $replica $chromosome]
}

proc ::cndb::panel::browse {} {
    variable win
    variable source
    set path [tk_getOpenFile -parent $win -title "Open chromosome trajectory" \
                  -filetypes {{{Chromosome trajectories} {.cndb .ndb}} {{All files} *}}]
    if {$path ne ""} {
        set source $path
        inspect 1
    }
}

proc ::cndb::panel::chooseTrajectory {path} {
    variable source
    show
    set source $path
    inspect
}

# One bundled catalog supplies both the model selector and its ChIP-seq inputs.
# Resolve only catalog entries, never construct storage URLs from user text.
proc ::cndb::panel::encodeMatches {query} {
    set matches {}
    set key [string tolower [string trim $query]]
    ::cndb::catalog::init
    dict for {label details} $::cndb::catalog::models {
        lassign $details url alias
        if {$key eq "" || [string first $key [string tolower "$label $alias"]] >= 0} {
            dict set matches $label $url
        }
    }
    return $matches
}

proc ::cndb::panel::filterEncode {} {
    variable win
    set row $win.body.encode
    set matches [encodeMatches $::cndb::panel::encodeQuery]
    $row.models configure -values [dict keys $matches]
    set count [dict size $matches]
    if {$count == 1} {
        $row.models current 0
    } elseif {$count} {
        $row.models set "Choose from $count models"
    } else {
        $row.models set "No matching model"
    }
    $row.models state [expr {$count ? "!disabled" : "disabled"}]
    $row.load state [expr {$count == 1 ? "!disabled" : "disabled"}]
}

proc ::cndb::panel::loadEncode {} {
    variable win
    variable source
    set row $win.body.encode
    set label [$row.models get]
    set matches [encodeMatches $::cndb::panel::encodeQuery]
    if {![dict exists $matches $label]} {focus $row.models; return}
    set source [dict get $matches $label]
    inspect 1
}

# Browsing the catalog must not replace the active stream or its track.
proc ::cndb::panel::allModels {} {
    variable win
    variable encodeQuery
    ::cndb::tools::page Source
    set encodeQuery ""
    set row $win.body.encode
    update idletasks
    focus $row.models
    event generate $row.models <Down>
}

proc ::cndb::panel::encodeControls {b} {
    set row [ttk::frame $b.encode]
    grid $row -columnspan 3 -sticky ew -padx {0 5} -pady {0 5}
    grid columnconfigure $row 2 -weight 1
    ttk::label $row.title -text "ENCODE" -width 8 -font TkHeadingFont
    ttk::entry $row.query -width 14 -textvariable ::cndb::panel::encodeQuery
    ttk::combobox $row.models -state readonly -width 32 -height 14
    ttk::button $row.load -text "Load model" -command ::cndb::panel::loadEncode
    grid $row.title $row.query $row.models $row.load -sticky ew -padx 2
    bind $row.models <<ComboboxSelected>> [list $row.load state !disabled]
    bind $row.query <Return> ::cndb::panel::loadEncode
    bind $row.models <Return> ::cndb::panel::loadEncode
    bind $row.query <Escape> [list $row.query delete 0 end]
    trace add variable ::cndb::panel::encodeQuery write ::cndb::panel::encodeChanged
    filterEncode
}

proc ::cndb::panel::encodeChanged {args} {filterEncode}

proc ::cndb::panel::example {name} {
    variable source
    variable trajectory
    if {$name in {ENCODE A673}} {
        if {$name eq "A673"} {
            set source https://encode-public.s3.amazonaws.com/2023/02/02/4f20cd70-8d00-4794-88f0-9cd6ecbbf059/ENCFF837YND.cndb
        } else {
            set source https://encode-public.s3.amazonaws.com/2023/02/02/7f75d816-342a-4b49-adbd-aaa499dc5201/ENCFF161DID.cndb
        }
        inspect
        if {$trajectory eq "replica1_chr1"} {loadSelected}
    } else {
        set source https://ndb.rice.edu/d/Mello_etal_2026_GM12878_500-frames/GM12878-chr21-500-frames.cndb
        inspect 1
    }
}

proc ::cndb::panel::inspect {{autoOpen 0}} {
    variable win
    variable source
    variable inspected
    variable trajectory
    variable choices
    variable replica
    set path [string trim $source]
    if {$path eq ""} {return}
    sourceChanged
    message "Reading trajectory names…"
    if {[catch {set names [::cndb::inspect $path]} reason]} {
        message $reason 1
        return
    }
    if {![llength $names]} {
        message "No trajectories found in this source." 1
        return
    }
    set inspected $path
    $win.body.source xview end
    $win.body.groups configure -values $names -state readonly
    set trajectory [lindex $names 0]
    $win.body.open state !disabled
    foreach name $names {
        if {![regexp {^(replica[0-9]+)_(chr.+)$} $name -> rep chr]} {
            set choices {}
            break
        }
        dict set choices $rep $chr $name
    }
    if {[llength $names] > 1} {
        grid $win.body.label
        grid $win.body.open
        grid $win.body.groups
    }
    if {[dict size $choices] && [llength $names] > 1} {
        set replicas [dict keys $choices]
        $win.body.label configure -text "Replica and chromosome"
        $win.body.pair.rep configure -values $replicas
        set replica [lindex $replicas 0]
        selectReplica
        grid remove $win.body.groups
        grid $win.body.pair
        if {[file tail $path] eq "ENCFF577IVZ.cndb" && [llength $names] == 7} {
            message "Partial Calu3 recovery · replica 2 for chr1, replica 1 for chr2–7. Choose a pair and click Open."
        } else {
            message "Choose a replica and chromosome, then click Open."
        }
    } elseif {[llength $names] == 1} {
        if {!$autoOpen} {
            grid $win.body.label
            grid $win.body.open
            grid $win.body.groups
            message "One trajectory found. Select Open to load the first frame."
        }
    } else {
        message "[llength $names] trajectories found. Choose a trajectory."
    }
    if {$autoOpen && [llength $names] == 1} {loadSelected}
}

proc ::cndb::panel::loadSelected {} {
    variable inspected
    variable trajectory
    variable molecule
    variable owned
    variable openedSource
    if {$inspected eq "" || $trajectory eq ""} {return}
    stop
    message "Opening $trajectory…"
    set next -1
    set old $molecule
    set replace [expr {$owned && $old >= 0 && [info exists ::cndb::streams($old)]}]
    if {[catch {
        set next [::cndb::open $inspected -trajectory $trajectory]
        set data [::cndb::stats $next]
        if {$replace && $openedSource eq $inspected} {
            # Preserve the palette and material across chromosomes. Reset
            # the filter so the newly selected chromosome is never hidden.
            set ::cndb::settings($next) [::cndb::appearance $old]
            ::cndb::draw $next
        }
    } reason]} {
        if {$next >= 0 && $next != $molecule} {
            catch {::cndb::close $next}
            catch {mol delete $next}
        }
        message $reason 1
        return
    }
    # Only replace a stream opened here. Never delete a resident trajectory
    # or a molecule the user attached from the active molecule selector.
    set molecule $next
    set openedSource $inspected
    if {$replace} {
        catch {::cndb::close $old}
        catch {mol delete $old}
        if {[dict get $data observed] && [llength [molinfo list]] == 1} {fit}
    }
    attach $next 1
}

proc ::cndb::panel::updateList {} {
    variable win
    variable known
    set known {}
    foreach m [molinfo list] {
        if {![info exists ::cndb::managed($m)]} {continue}
        set name [lindex [molinfo $m get name] 0]
        dict set known $m "$m   ·   [file tail $name]"
    }
    $win.body.active configure -values [dict values $known]
}

proc ::cndb::panel::selectActive {} {
    variable known
    variable win
    set selected [lindex [dict keys $known] [$win.body.active current]]
    if {$selected ne ""} {attach $selected}
}

proc ::cndb::panel::showControls {enabled} {
    variable win
    variable known
    foreach widget {rule active release seek nav playback avg colors legend views details} {
        if {$enabled || ([dict size $known] && $widget in {rule active release})} {
            grid $win.body.$widget
        } else {
            grid remove $win.body.$widget
        }
    }
}

# A File > New Molecule load already has a VMD molecule, camera and frames.
# Attach to it in place. No re-opening or conversion to a stream is required.
proc ::cndb::panel::attach {m {fromPanel 0}} {
    variable win
    variable molecule
    variable source
    variable resident
    variable owned
    variable active
    variable known
    if {$m ni [molinfo list] || ![info exists ::cndb::managed($m)]} {return}
    if {![winfo exists $win] || ![winfo ismapped $win]} {
        if {[catch {menu cndb_stream on}] || ![winfo exists $win]} {show}
    }
    stop
    set molecule $m
    set resident [expr {![info exists ::cndb::streams($m)]}]
    set owned $fromPanel
    updateList
    showControls 1
    set active [dict get $known $m]
    if {$resident} {
        set source [lindex [molinfo $m get filename] 0 0]
        $win.body.source xview end
        $win.body.release configure -text "Detach"
    } else {
        $win.body.release configure -text "Keep frame"
    }
    firstView
    defaultSmoothView
    syncAppearance
    refresh [currentStats]
    ::cndb::tools::sync
}

proc ::cndb::panel::currentStats {} {
    variable resident
    variable molecule
    if {!$resident} {return [::cndb::stats $molecule]}
    lassign [molinfo $molecule get {frame numframes numatoms}] at count total
    set observed $total
    if {[dict get $::cndb::model($molecule) mask] ne "all"} {
        set actual [atomselect $molecule [dict get $::cndb::model($molecule) mask]]
        try {set observed [$actual num]} finally {$actual delete}
    }
    return [dict create position $at frames $count total $total observed $observed requests 0]
}

# The VMD main slider, animation commands and asynchronous file loads can all
# change frame information. Coalesce them outside the VMD variable traces.
proc ::cndb::panel::queueSync {m} {
    variable molecule
    variable syncPending
    if {$m != $molecule || $syncPending ne ""} {return}
    set syncPending [after idle ::cndb::panel::syncLocal]
}

proc ::cndb::panel::syncLocal {} {
    variable syncPending
    variable resident
    variable molecule
    variable win
    set syncPending ""
    if {$molecule < 0 || ![winfo exists $win.body]} {return}
    if {$molecule ni [molinfo list] || ![info exists ::cndb::managed($molecule)]} {
        release
    } elseif {$resident && [molinfo $molecule get numframes] > 0} {
        refresh [currentStats]
    }
}

proc ::cndb::panel::updateCount {} {
    variable molecule
    variable visible
    if {[::cndb::reps::isNative $molecule]} {set visible "VMD selection"; return}
    set sites [atomselect $molecule [::cndb::visibleSelection $molecule]]
    try {set visible "[$sites num] sites shown"} finally {$sites delete}
}

proc ::cndb::panel::chooseView {} {
    variable view
    variable molecule
    if {[catch {
        ::cndb::compartment $molecule $view
        updateCount
        display update
    } reason]} {
        if {$molecule ni [molinfo list]} {release}
        message $reason 1
    }
}

proc ::cndb::panel::refresh {data} {
    variable win
    variable resident
    variable molecule
    variable position
    variable entry
    variable slider
    variable last
    variable limit
    variable key
    variable details
    set position [dict get $data position]
    set entry $position
    set slider $position
    variable rangeOwner
    variable playFirst
    variable playLast
    set newLast [expr {[dict get $data frames] - 1}]
    # An asynchronous resident read grows the range. Follow the last
    # frame unless the user set a narrower bound on this trajectory.
    if {$rangeOwner != $molecule || $newLast < $last} {
        if {$rangeOwner != $molecule} {
            variable playMode
            variable reverse
            set playMode Once
            set reverse 0
        }
        set rangeOwner $molecule
        set playFirst 0
        set playLast $newLast
    } elseif {$newLast > $last} {
        if {$playLast eq $last} {set playLast $newLast}
        if {$::cndb::tools::last eq $last} {set ::cndb::tools::last $newLast}
    }
    set last $newLast
    set limit "of $last"
    set alignmentWarning [defaultAlignment $molecule $data]
    syncAverage
    if {$resident} {
        set key "In memory"
    } else {
        set key "Source ID   [dict get $data frame_id]"
    }
    set details "[dict get $data observed] / [dict get $data total] sites observed"
    if {[dict exists $data format_version]} {
        set version [dict get $data format_version]
        if {$version eq "ndb"} {
            append details "    ·    NDB"
        } else {
            append details "    ·    CNDB $version"
            if {[dict get $data indexed]} {append details " (indexed)"}
        }
    }
    if {[dict get $data requests] > 0} {
        append details [format "    ·    %.2f MB streamed in %d requests" \
            [expr {[dict get $data bytes]/1e6}] [dict get $data requests]]
    }
    $win.body.seek configure -to [expr {max(1, $last)}]
    $win.body.seek state [expr {$last ? "!disabled" : "disabled"}]
    set nav $win.body.nav
    $nav.previous state [expr {$position > 0 ? "!disabled" : "disabled"}]
    $nav.next state [expr {$position < $last ? "!disabled" : "disabled"}]
    $nav.play state [expr {$last ? "!disabled" : "disabled"}]
    foreach control {fps mode reverse first last} {
        $win.body.playback.$control state [expr {$last && !$::cndb::tools::busy ? "!disabled" : "disabled"}]
    }
    $nav.entry state !disabled
    $nav.go state !disabled
    $win.body.release state !disabled
    set native [::cndb::reps::isNative $molecule]
    foreach button {all a b other} {
        $win.body.views.$button state [expr {$native ? "disabled" : "!disabled"}]
    }
    $win.body.views.vmd state !disabled
    if {$::cndb::tools::busy} {::cndb::tools::lockNavigation}
    updateCount
    if {$alignmentWarning ne ""} {
        message $alignmentWarning 1
    } elseif {$native && [dict get $data observed] < [dict get $data total]} {
        message "VMD selection: use user > 0.5 to hide missing sites. NewTube may join gaps."
    } elseif {[info exists ::cndb::rgb::moving($molecule)] && [info exists ::cndb::tracks::active($molecule)]} {
        message "Playback preview · Larger markers show stronger signal. Pause for full RGB."
    } elseif {[dict get $data observed] < [dict get $data total]} {
        message "For measurements or export, select observed sites with user > 0.5"
    } elseif {[dict get $::cndb::model($molecule) geometry] eq "CPK"} {
        message "Bonded spheres preserve chain breaks and isolated sites."
    } else {
        message ""
    }
}

proc ::cndb::panel::release {} {
    variable win
    variable resident
    variable owned
    variable view
    variable visible
    variable molecule
    variable active
    variable details
    variable key
    variable limit
    variable entry
    variable slider
    stop
    if {!$resident && $molecule >= 0} {catch {::cndb::close $molecule}}
    set molecule -1
    set owned 0
    set resident 0
    set view All
    set visible ""
    set active "No trajectory open"
    set details ""
    set key ""
    set limit ""
    set entry 0
    set slider 0
    if {[winfo exists $win.body]} {
        foreach widget {seek nav.previous nav.next nav.play nav.entry nav.go release
                        views.all views.a views.b views.other views.vmd} {
            $win.body.$widget state disabled
        }
        syncAppearance
        updateList
        showControls 0
        ::cndb::tools::sync
        message "Filter by sample or ID, choose a file, or paste a CNDB URL."
    }
}

proc ::cndb::panel::seek {target} {
    variable molecule
    variable resident
    variable position
    variable last
    variable entry
    variable slider
    variable mainPlayback
    if {$molecule < 0} {return 0}
    if {$mainPlayback && [molinfo top] != $molecule} {stop; return 0}
    if {[catch {
        if {![regexp {^[0-9]+$} $target] || [scan $target %lld index] != 1 || $index > $last} {
            error "Enter a frame position between 0 and $last."
        }
        if {$index != $position} {
            if {$resident} {
                molinfo $molecule set frame $index
            } else {
                ::cndb::frame $molecule $index 1
            }
        }
        refresh [currentStats]
    } reason]} {
        stop
        set entry $position
        set slider $position
        if {[llength [info commands ::molinfo]] && $molecule ni [molinfo list]} {release}
        message $reason 1
        return 0
    }
    return 1
}

# One timer drives both streamed and resident panel playback. Advance one
# frame per tick even on slow reads. Subtract actual read and redraw time
# from the next delay rather than adding it on top of a fixed interval.
proc ::cndb::panel::playTick {{starting 0}} {
    variable playing
    variable pending
    variable playFirst
    variable playLast
    variable playFPS
    variable playMode
    variable position
    variable last
    variable direction
    variable reverse
    if {!$playing} {return}
    set pending ""
    set started [clock milliseconds]
    if {![regexp {^[0-9]{1,3}$} $playFPS] || [scan $playFPS %d fps] != 1 ||
        $fps < 1 || $fps > 120} {
        stop
        message "Choose a playback speed from 1 to 120 FPS." 1
        return
    }
    if {![regexp {^[0-9]+$} $playFirst] || ![regexp {^[0-9]+$} $playLast] ||
        [scan $playFirst %lld lo] != 1 || [scan $playLast %lld hi] != 1 ||
        $lo > $hi || $hi > $last} {
        stop
        message "Choose a playback range between 0 and $last, first frame ≤ last frame." 1
        return
    }
    set start [expr {$direction > 0 ? $lo : $hi}]
    set end [expr {$direction > 0 ? $hi : $lo}]
    if {$position < $lo || $position > $hi || $lo == $hi} {
        set next $start
    } elseif {$position != $end} {
        set next [expr {$position+$direction}]
    } elseif {$playMode eq "Ping-pong"} {
        set direction [expr {-$direction}]
        set reverse [expr {$direction < 0}]
        set next [expr {$position+$direction}]
    } elseif {$starting || $playMode eq "Loop"} {
        set next $start
    } else {
        stop
        return
    }
    seek $next
    if {!$playing} {return}
    if {$lo == $hi || ($playMode eq "Once" && $position == $end)} {
        stop
        return
    }
    set delay [expr {max(1,round(1000.0/$fps)-([clock milliseconds]-$started))}]
    set pending [after $delay ::cndb::panel::playTick]
}

proc ::cndb::panel::navigate {step} {
    variable position
    variable entry
    stop
    if {$step == 0} {
        seek $entry
    } else {
        seek [expr {$position + $step}]
    }
}

proc ::cndb::panel::scrub {value} {
    variable pending
    variable entry
    stop
    set entry [expr {round($value)}]
    # Coalesce drag events so a long slider move makes one range request.
    set pending [after 120 [list ::cndb::panel::seek $entry]]
}

proc ::cndb::panel::togglePlay {} {
    variable playing
    variable reverse
    if {$playing} {
        commitAverage
        stop
        return
    }
    startPlaying [expr {$reverse ? -1 : 1}] 0
}

proc ::cndb::panel::startPlaying {step fromMain} {
    variable win
    variable playing
    variable mainPlayback
    variable direction
    variable reverse
    variable molecule
    variable resident
    variable suppressMain
    if {$molecule < 0 || $::cndb::tools::busy} {return}
    stop
    set mainPlayback $fromMain
    if {![commitAverage]} {stop; return}
    if {$resident && [molinfo top] == $molecule} {
        set suppressMain 1
        try {animate pause} finally {set suppressMain 0}
    }
    set direction $step
    set reverse [expr {$step < 0}]
    set playing 1
    $win.body.nav.play configure -text Pause
    playTick 1
}

proc ::cndb::panel::playbackControls {b} {
    set row [ttk::frame $b.playback]
    grid $row -columnspan 3 -sticky ew -pady {6 0}
    ttk::label $row.speed -text "Preview FPS"
    ttk::spinbox $row.fps -from 1 -to 120 -width 4 -justify right -textvariable ::cndb::panel::playFPS
    ttk::combobox $row.mode -width 9 -state readonly -values {Once Loop Ping-pong} \
        -textvariable ::cndb::panel::playMode
    ttk::checkbutton $row.reverse -text Reverse -variable ::cndb::panel::reverse \
        -command {set ::cndb::panel::direction [expr {$::cndb::panel::reverse ? -1 : 1}]}
    ttk::label $row.from -text From
    ttk::label $row.to -text to
    foreach {key var} {first playFirst last playLast} {
        ttk::entry $row.$key -textvariable ::cndb::panel::$var -width 6 -justify right
        bind $row.$key <FocusIn> ::cndb::panel::stop
        bind $row.$key <Return> ::cndb::panel::togglePlay
    }
    pack $row.speed $row.fps $row.mode $row.reverse -side left -padx 3
    pack $row.last $row.to $row.first $row.from -side right -padx 3
}

proc ::cndb::panel::show {} {
    variable win
    variable source
    if {[winfo exists $win]} {
        wm deiconify $win
        raise $win
        return $win
    }
    toplevel $win
    wm title $win "CNDB Trajectory"
    wm minsize $win 580 142
    set b [ttk::frame $win.body -padding {16 10}]
    pack $b -fill both -expand 1
    grid columnconfigure $b 0 -weight 1
    ttk::frame $b.title
    ttk::menubutton $b.examples -text Examples -menu $b.examples.list
    set examples [menu $b.examples.list -tearoff 0]
    $examples add command -label "ENCODE   ·   chr1" -command {::cndb::panel::example ENCODE}
    $examples add command -label "NDB   ·   GM12878 chr21" -command {::cndb::panel::example NDB}
    $examples add command -label "ENCODE   ·   A673 chr1" -command {::cndb::panel::example A673}
    ttk::entry $b.source -textvariable ::cndb::panel::source -width 44
    ttk::button $b.browse -text "Local file…" -command ::cndb::panel::browse
    ttk::button $b.inspect -text "Load URL" -command {::cndb::panel::inspect 1}
    grid $b.title -row 0 -column 0 -sticky w -pady {0 4}
    ttk::button $b.allModels -text "All ENCODE ([dict size [encodeMatches {}]])" -command ::cndb::panel::allModels
    grid $b.allModels -row 0 -column 1 -sticky e -pady {0 4}
    grid $b.examples -row 0 -column 2 -sticky e -pady {0 4} -padx {0 5}
    encodeControls $b
    ::cndb::catalog::controls $b
    grid $b.source $b.browse $b.inspect -sticky ew -padx {0 5}
    bind $b.source <Return> {::cndb::panel::inspect 1}
    ttk::label $b.label -text Trajectory -font TkHeadingFont
    ttk::combobox $b.groups -textvariable ::cndb::panel::trajectory -height 14 -state disabled
    ttk::button $b.open -text Open -command ::cndb::panel::loadSelected
    grid $b.label -columnspan 3 -sticky w -pady {12 4}
    grid $b.groups - $b.open -sticky ew -padx {0 5}
    set pair [ttk::frame $b.pair]
    grid $pair -row [dict get [grid info $b.groups] -row] -column 0 -columnspan 2 -sticky ew -padx {0 5}
    grid remove $pair
    grid columnconfigure $pair {0 1} -weight 1 -uniform choices
    ttk::combobox $pair.rep -textvariable ::cndb::panel::replica -state readonly -width 12 -height 14
    ttk::combobox $pair.chr -textvariable ::cndb::panel::chromosome -state readonly -width 12 -height 14
    grid $pair.rep $pair.chr -sticky ew
    bind $pair.rep <<ComboboxSelected>> ::cndb::panel::selectReplica
    bind $pair.chr <<ComboboxSelected>> ::cndb::panel::selectChromosome
    bind $b.groups <Return> ::cndb::panel::loadSelected
    ttk::separator $b.rule
    grid $b.rule -columnspan 3 -sticky ew -pady 8
    ttk::combobox $b.active -textvariable ::cndb::panel::active -state readonly \
        -postcommand ::cndb::panel::updateList
    bind $b.active <<ComboboxSelected>> ::cndb::panel::selectActive
    ttk::button $b.release -text "Keep frame" -command ::cndb::panel::release
    grid $b.active - $b.release -sticky ew -padx {0 5}
    ttk::scale $b.seek -from 0 -to 1 -variable ::cndb::panel::slider -command ::cndb::panel::scrub
    grid $b.seek -columnspan 3 -sticky ew -pady 6
    set nav [ttk::frame $b.nav]
    grid $nav -columnspan 3 -sticky ew
    grid columnconfigure $nav 7 -weight 1
    ttk::button $nav.previous -text Previous -width 8 -command {::cndb::panel::navigate -1}
    ttk::button $nav.play -text Play -width 6 -command ::cndb::panel::togglePlay
    ttk::button $nav.next -text Next -width 6 -command {::cndb::panel::navigate 1}
    ttk::label $nav.frame -text "Frame"
    ttk::entry $nav.entry -textvariable ::cndb::panel::entry -width 7 -justify right
    bind $nav.entry <Return> {::cndb::panel::navigate 0}
    bind $nav.entry <FocusIn> ::cndb::panel::stop
    ttk::label $nav.limit -textvariable ::cndb::panel::limit
    ttk::button $nav.go -text Go -width 4 -command {::cndb::panel::navigate 0}
    ttk::label $nav.key -textvariable ::cndb::panel::key -anchor e
    grid $nav.previous $nav.play $nav.next $nav.frame $nav.entry $nav.limit $nav.go $nav.key -padx 2 -sticky ew
    playbackControls $b
    set avg [ttk::frame $b.avg]
    grid $avg -columnspan 3 -sticky ew -pady {6 0}
    ttk::label $avg.label -text "Smoothing" -font TkHeadingFont
    ttk::label $avg.sign -text "±"
    ttk::spinbox $avg.radius -from 0 -to 100 -width 4 -justify right \
        -textvariable ::cndb::panel::radius -command ::cndb::panel::commitAverage
    bind $avg.radius <Return> ::cndb::panel::commitAverage
    ttk::label $avg.unit -text "frames"
    ttk::label $avg.summary -textvariable ::cndb::panel::averageLabel
    pack $avg.label $avg.sign $avg.radius $avg.unit -side left -padx 4
    alignmentControls $avg
    pack $avg.summary -side right -padx 4
    displayControls $b
    set views [ttk::frame $b.views]
    grid $views -columnspan 3 -sticky ew -pady {8 0}
    ttk::label $views.title -text Show -width 9 -font TkHeadingFont
    foreach mode {All A B Other} {
        ttk::radiobutton $views.[string tolower $mode] -text $mode -value $mode \
            -variable ::cndb::panel::view -command ::cndb::panel::chooseView
    }
    ttk::label $views.count -textvariable ::cndb::panel::visible -anchor e
    ttk::button $views.vmd -text "VMD Reps…" -command ::cndb::panel::editInVMD
    grid columnconfigure $views 6 -weight 1
    grid $views.title $views.all $views.a $views.b $views.other $views.vmd $views.count -padx 4 -sticky ew
    ttk::label $b.details -textvariable ::cndb::panel::details
    ttk::label $b.status -textvariable ::cndb::panel::status -wraplength 555 -justify left
    grid $b.details -columnspan 3 -sticky w -pady {8 2}
    grid $b.status -columnspan 3 -sticky w
    ::cndb::tools::build $b
    bind $win <Unmap> {if {[string equal %W .cndb_stream]} {::cndb::panel::stop}}
    bind $win <Destroy> {if {[string equal %W .cndb_stream]} {
        trace remove variable ::cndb::panel::encodeQuery write ::cndb::panel::encodeChanged
        trace remove variable ::cndb::panel::source write ::cndb::panel::sourceChanged
        ::cndb::panel::release
    }}
    trace add variable source write ::cndb::panel::sourceChanged
    sourceChanged
    release
    focus $b.source
    return $win
}
