# VMD's bundled CNDB trajectory controls. The reader supplies ::cndb::*.
package provide cndb_panel 1.0

namespace eval ::cndb::panel {
    variable win .cndb_stream
    variable source ""
    variable inspected ""
    variable trajectory ""
    variable choices {}
    variable replica ""
    variable chromosome ""
    variable molecule -1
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
    variable registered
    if {![info exists registered]} {set registered 0}
}

proc ::cndb::panel::register {} {
    variable registered
    if {$registered || ![info exists ::tk_version]} {return}
    if {[llength [info commands ::vmd_install_extension]]} {
        ::vmd_install_extension cndb_panel ::cndb::panel::show "Visualization/CNDB Trajectory" cndb_stream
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
    variable win
    if {$pending ne ""} {after cancel $pending}
    set pending ""
    set playing 0
    if {[winfo exists $win.body.nav.play]} {$win.body.nav.play configure -text Play}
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
    grid remove $win.body.pair
    grid $win.body.groups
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
        inspect
    }
}

proc ::cndb::panel::inspect {} {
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
    if {[dict size $choices]} {
        set replicas [dict keys $choices]
        $win.body.label configure -text "Replica and chromosome"
        $win.body.pair.rep configure -values $replicas
        set replica [lindex $replicas 0]
        selectReplica
        grid remove $win.body.groups
        grid $win.body.pair
        message "[llength $names] trajectories in [llength $replicas] replicas."
    } elseif {[llength $names] == 1} {
        message "One trajectory found. Select Open to load the first frame."
    } else {
        message "[llength $names] trajectories found. Choose a trajectory."
    }
}

proc ::cndb::panel::loadSelected {} {
    variable inspected
    variable trajectory
    variable molecule
    variable active
    if {$inspected eq "" || $trajectory eq ""} {return}
    stop
    message "Opening $trajectory…"
    set next -1
    if {[catch {
        set next [::cndb::open $inspected -trajectory $trajectory]
        set data [::cndb::stats $next]
    } reason]} {
        if {$next >= 0 && $next != $molecule} {
            catch {::cndb::close $next}
            catch {mol delete $next}
        }
        message $reason 1
        return
    }
    set old $molecule
    set molecule $next
    variable view
    set view All
    set active "Molecule $molecule   ·   [file tail [lindex [split $inspected ?] 0]]   ·   $trajectory"
    if {$old >= 0 && $old != $next} {
        catch {::cndb::close $old}
        catch {mol delete $old}
        if {[dict get $data observed]} {display resetview}
    }
    refresh $data
}

proc ::cndb::panel::updateCount {} {
    variable molecule
    variable visible
    # The first managed representation is the backbone. Its selection
    # includes all visible sites, even isolated sites with no bonds.
    set rep [mol repindex $molecule [lindex $::cndb::managed($molecule) 0]]
    set visible ""
    if {$rep < 0} {return}
    set selection [lindex [molinfo $molecule get [list [list selection $rep]]] 0]
    set sites [atomselect $molecule $selection]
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
    set last [expr {[dict get $data frames] - 1}]
    set limit "of $last"
    set key "Source ID   [dict get $data frame_id]"
    set details "[dict get $data observed] / [dict get $data total] sites observed"
    if {[dict get $data requests] > 0} {
        append details "    ·    [dict get $data bytes] bytes received in [dict get $data requests] requests"
    }
    $win.body.seek configure -to [expr {max(1, $last)}]
    $win.body.seek state [expr {$last ? "!disabled" : "disabled"}]
    set nav $win.body.nav
    $nav.previous state [expr {$position > 0 ? "!disabled" : "disabled"}]
    $nav.next state [expr {$position < $last ? "!disabled" : "disabled"}]
    $nav.play state [expr {$last ? "!disabled" : "disabled"}]
    $nav.entry state !disabled
    $nav.go state !disabled
    $win.body.release state !disabled
    foreach button {all a b other} {$win.body.views.$button state !disabled}
    updateCount
    if {[dict get $data observed] < [dict get $data total]} {
        message "For measurements or export, select observed sites with user > 0.5"
    } else {
        message ""
    }
}

proc ::cndb::panel::release {} {
    variable win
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
    if {$molecule >= 0} {catch {::cndb::close $molecule}}
    set molecule -1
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
                        views.all views.a views.b views.other} {
            $win.body.$widget state disabled
        }
        message ""
    }
}

proc ::cndb::panel::seek {target} {
    variable molecule
    variable position
    variable last
    variable entry
    variable slider
    variable pending
    variable playing
    if {$molecule < 0} {return}
    if {[catch {
        if {![regexp {^[0-9]+$} $target] || [scan $target %lld index] != 1 || $index > $last} {
            error "Enter a frame position between 0 and $last."
        }
        if {$index != $position} {::cndb::frame $molecule $index}
        refresh [::cndb::stats $molecule]
    } reason]} {
        stop
        set entry $position
        set slider $position
        if {[llength [info commands ::molinfo]] && $molecule ni [molinfo list]} {release}
        message $reason 1
        return
    }
    if {$playing && $position < $last} {
        set pending [after 100 [list ::cndb::panel::seek [expr {$position + 1}]]]
    } else {
        stop
    }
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
    variable win
    variable playing
    variable position
    variable last
    if {$playing} {stop; return}
    stop
    set playing 1
    $win.body.nav.play configure -text Pause
    seek [expr {$position < $last ? $position + 1 : 0}]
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
    wm minsize $win 580 300
    set b [ttk::frame $win.body -padding 16]
    pack $b -fill both -expand 1
    grid columnconfigure $b 0 -weight 1
    ttk::label $b.title -text "File or URL" -font TkHeadingFont
    ttk::entry $b.source -textvariable ::cndb::panel::source -width 44
    ttk::button $b.browse -text "Browse…" -command ::cndb::panel::browse
    ttk::button $b.inspect -text Inspect -command ::cndb::panel::inspect
    grid $b.title -row 0 -column 0 -sticky w -pady {0 4}
    grid $b.source $b.browse $b.inspect -sticky ew -padx {0 5}
    bind $b.source <Return> ::cndb::panel::inspect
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
    grid $b.rule -columnspan 3 -sticky ew -pady 14
    ttk::label $b.active -textvariable ::cndb::panel::active -font TkHeadingFont -wraplength 430
    ttk::button $b.release -text "Keep snapshot" -command ::cndb::panel::release
    grid $b.active - $b.release -sticky ew -padx {0 5}
    ttk::scale $b.seek -from 0 -to 1 -variable ::cndb::panel::slider -command ::cndb::panel::scrub
    grid $b.seek -columnspan 3 -sticky ew -pady 8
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
    set views [ttk::frame $b.views]
    grid $views -columnspan 3 -sticky ew -pady {12 0}
    ttk::label $views.title -text Compartments -font TkHeadingFont
    foreach mode {All A B Other} {
        ttk::radiobutton $views.[string tolower $mode] -text $mode -value $mode \
            -variable ::cndb::panel::view -command ::cndb::panel::chooseView
    }
    ttk::label $views.count -textvariable ::cndb::panel::visible -anchor e
    grid columnconfigure $views 5 -weight 1
    grid $views.title $views.all $views.a $views.b $views.other $views.count -padx 4 -sticky ew
    ttk::label $b.details -textvariable ::cndb::panel::details
    ttk::label $b.status -textvariable ::cndb::panel::status -wraplength 555 -justify left
    grid $b.details -columnspan 3 -sticky w -pady {12 4}
    grid $b.status -columnspan 3 -sticky w
    bind $win <Unmap> {if {[string equal %W .cndb_stream]} {::cndb::panel::stop}}
    bind $win <Destroy> {if {[string equal %W .cndb_stream]} {
        trace remove variable ::cndb::panel::source write ::cndb::panel::sourceChanged
        ::cndb::panel::release
    }}
    trace add variable source write ::cndb::panel::sourceChanged
    sourceChanged
    release
    focus $b.source
    return $win
}
