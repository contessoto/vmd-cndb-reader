# Temporal smoothing is independent of GLSL and the spatial NewTube spline.
# VMD owns the multi-frame backbone. A streamed molecule has one timestep,
# so the reader supplies its averaged coordinates before VMD draws it.
namespace eval ::cndb {
    variable radii
}

proc ::cndb::smooth {m {radius ""}} {
    variable managed
    variable radii
    variable streams
    variable infoByMol
    if {![info exists managed($m)]} {error "No CNDB representations for molecule $m"}
    set old [expr {[info exists radii($m)] ? $radii($m) : 0}]
    if {$radius eq ""} {return $old}
    if {![regexp {^[0-9]{1,3}$} $radius] || [scan $radius %d r] != 1 || $r > 100} {
        error "Choose 0 to 100 neighboring frames per side."
    }
    if {$old == $r} {return $r}
    if {[::cndb::movie::busy]} {error "Finish the movie before changing smoothing."}
    set radii($m) $r
    try {
        if {[info exists streams($m)]} {
            frame $m [dict get $infoByMol($m) position]
        } else {
            ::cndb::rgb::paint $m
        }
    } on error {msg opts} {
        set radii($m) $old
        return -options $opts $msg
    }
    syncRadius $m
    display update
    return $r
}

proc ::cndb::syncRadius {m} {
    variable managed
    set radius [smooth $m]
    foreach name $managed($m) {
        set rep [mol repindex $m $name]
        if {$rep >= 0 && [mol smoothrep $m $rep] != $radius} {
            mol smoothrep $m $rep $radius
        }
    }
}

# VMD averages native representations but not custom graphics. Use the
# same range for the paused RGB curve and the moving track markers. Only
# the selection's frame changes, never a resident timestep or its coordinates.
proc ::cndb::displayXYZ {m sel} {
    variable streams
    set r [smooth $m]
    if {!$r || [info exists streams($m)] || [molinfo $m get numframes] < 2} {
        return [$sel get {x y z}]
    }
    set pos [molinfo $m get frame]
    set last [expr {[molinfo $m get numframes] - 1}]
    set a [expr {max(0,$pos-$r)}]
    set b [expr {min($last,$pos+$r)}]
    set coords [measure avpos $sel first $a last $b]
    set n [expr {$b-$a+1}]
    if {$n == 2*$r+1} {return $coords}
    set saved [$sel frame]
    try {
        foreach edge [list $a $b] extra [list [expr {$a-$pos+$r}] [expr {$pos+$r-$b}]] {
            if {!$extra} {continue}
            $sel frame $edge
            set coords [lmap xyz $coords endpoint [$sel get {x y z}] {
                vecscale [expr {1.0/($n+$extra)}] [vecadd [vecscale $n $xyz] [vecscale $extra $endpoint]]
            }]
            incr n $extra
        }
    } finally {$sel frame $saved}
    return $coords
}

namespace eval ::cndb::panel {
    variable radius 0
    variable averageLabel ""
    variable appliedAverage {}
}

proc ::cndb::panel::syncAverage {} {
    variable molecule
    variable radius
    variable averageLabel
    variable win
    variable last
    variable alignMode
    variable reference
    variable appliedAverage
    set r [::cndb::smooth $molecule]
    set pose [::cndb::alignment $molecule]
    # A timer may refresh while the user is still typing.
    if {$appliedAverage ne [list $molecule $r $pose]} {
        set radius $r
        lassign $pose alignMode reference
        set appliedAverage [list $molecule $r $pose]
    }
    set averageLabel [expr {$r ? "[expr {2*$r+1}]-frame average" : "Off"}]
    set enabled [expr {$last && !$::cndb::tools::busy}]
    foreach key {radius mode ref} {
        $win.body.avg.$key state [expr {$enabled ? "!disabled" : "disabled"}]
    }
}

# Commit entry edits even when Tk buttons do not take keyboard focus (macOS).
proc ::cndb::panel::commitAverage {{modeSelected 0}} {
    variable molecule
    variable radius
    variable alignMode
    variable reference
    variable win
    variable appliedAverage
    if {$molecule < 0 || ![info exists ::cndb::managed($molecule)] ||
        ![winfo exists $win.body.avg] || $::cndb::tools::busy} {return 1}
    # Let a user select a nonempty reference before enabling the fit.
    set desired [expr {$alignMode eq "Original" ? [list Original 0] : [list $alignMode $reference]}]
    # Selecting Original explicitly opts out of deferred centering on an
    # empty frame. Editing only the smoothing radius must keep it pending.
    set applyPose [expr {$modeSelected || $desired ne [::cndb::alignment $molecule]}]
    if {$radius eq [::cndb::smooth $molecule] && !$applyPose} {return 1}
    if {[catch {
        if {$radius eq ""} {error "Enter a smoothing radius from 0 to 100."}
        ::cndb::smooth $molecule $radius
        if {$applyPose} {::cndb::alignment $molecule $alignMode $reference}
    } reason]} {
        set appliedAverage {}
        syncAverage
        message $reason 1
        return 0
    }
    set appliedAverage {}
    refresh [currentStats]
    return 1
}

proc ::cndb::panel::applyAverage {m value} {
    variable molecule
    variable win
    variable appliedAverage
    if {![info exists ::cndb::managed($m)] || $m ni [molinfo list]} {return}
    set active [expr {$m == $molecule && [winfo exists $win.body]}]
    if {$active} {set appliedAverage {}}
    if {[catch {
        if {$value eq ""} {error "Choose 0 to 100 neighboring frames per side."}
        ::cndb::smooth $m $value
    } reason]} {
        ::cndb::syncRadius $m
        if {$active} {syncAverage; message $reason 1} else {puts stderr "cndb: $reason"}
        return
    }
    if {$active} {refresh [currentStats]}
}

# A change in Graphical Representations is logged as "mol smoothrep M R N".
# Defer all VMD calls until the trace returns. Ignore unrelated representations
# and events superseded by another slider change.
proc ::cndb::panel::averageChanged {m rep r} {
    if {![info exists ::cndb::managed($m)] || $m ni [molinfo list] ||
        $rep >= [molinfo $m get numreps] || [mol repname $m $rep] ni $::cndb::managed($m) ||
        [mol smoothrep $m $rep] != $r || [::cndb::smooth $m] == $r} {return}
    applyAverage $m $r
}
