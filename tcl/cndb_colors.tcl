# Bundled CNDB visualization. ColorID is local to a representation, so a
# chromatin type such as NA cannot change the colors of an unrelated molecule.
namespace eval ::cndb {
    variable compartments {A red3 A1 red3 A2 pink B blue3 B1 blue3 B2 blue2 B3 cyan3 B4 iceblue}
    variable views
    variable baseSelections
    variable pending
    variable managed
}

# Restrict just the representations owned by this reader. Keep the original
# selection (including the observation mask) for each stable rep name.
proc ::cndb::compartment {molid mode} {
    variable views
    variable baseSelections
    variable compartments
    if {![info exists baseSelections($molid)] || $molid ni [molinfo list]} {
        error "No CNDB representations for molecule $molid"
    }
    switch -exact -- $mode {
        All {set subset all}
        A - B {set subset "type [dict keys $compartments $mode*]"}
        Other {set subset "not (type [dict keys $compartments])"}
        default {error "Choose All, A, B or Other"}
    }
    dict for {name original} $baseSelections($molid) {
        set rep [mol repindex $molid $name]
        if {$rep < 0} {continue}
        set selection $original
        if {$mode ne "All"} {set selection "($original) and ($subset)"}
        mol modselect $rep $molid $selection
    }
    set views($molid) $mode
}

# CNDB trajectories can use reduced units or microscopy coordinates. Size the
# drawing from a sample of backbone distances without altering atom radii.
proc ::cndb::drawing_sizes {molid} {
    set sample [atomselect $molid {index < 256}]
    try {
        set xyz [$sample get {x y z}]
        set radius [lindex [$sample get radius] 0]
        set lengths {}
        set i 0
        foreach neighbors [$sample getbonds] {
            set j [expr {$i + 1}]
            if {$j < [llength $xyz] && $j in $neighbors} {
                set d [veclength [vecsub [lindex $xyz $i] [lindex $xyz $j]]]
                if {$d > 0} {lappend lengths $d}
            }
            incr i
        }
    } finally {
        $sample delete
    }
    set spacing 1.0
    if {[llength $lengths]} {
        set spacing [lindex [lsort -real $lengths] [expr {[llength $lengths] / 2}]]
    }
    if {$radius <= 0} {set radius 0.5}
    return [list [expr {0.12 * $spacing}] [expr {0.36 * $spacing / $radius}]]
}

# Also called explicitly after a streaming reader replaces the topology.
proc ::cndb::colorize {molid {filter all}} {
    variable compartments
    variable baseSelections
    variable views
    variable managed
    variable pending
    unset -nocomplain pending($molid)
    set atoms [atomselect $molid all]
    try {
        set types [lsort -unique [$atoms get type]]
    } finally {
        $atoms delete
    }
    lassign [drawing_sizes $molid] bondRadius sphereScale
    set styles [list [list all gray [list Bonds $bondRadius 12]]]
    set spheres [list VDW $sphereScale 16]
    foreach {label color} $compartments {
        if {$label in $types} {
            lappend styles [list "type '$label'" $color $spheres]
        }
    }
    foreach label $types {
        if {![dict exists $compartments $label]} {
            lappend styles [list "not (type [dict keys $compartments])" gray $spheres]
            break
        }
    }

    # VMD renumbers representations when one is removed. Keep stable names so
    # refreshing the reader does not remove representations added by the user.
    set reps {}
    if {[info exists managed($molid)]} {
        foreach name $managed($molid) {
            if {[mol repindex $molid $name] >= 0} {lappend reps $name}
        }
    } elseif {[molinfo $molid get numreps] == 1 &&
              [molinfo $molid get {{rep 0} {selection 0} {color 0}}] eq {Lines all Name}} {
        lappend reps [mol repname $molid 0]
    }
    set index 0
    set originals {}
    foreach style $styles {
        lassign $style selection color geometry
        if {$filter ne "all"} {
            set selection "($filter) and ($selection)"
        }
        if {$index == [llength $reps]} {
            set rep [molinfo $molid get numreps]
            mol addrep $molid
            lappend reps [mol repname $molid $rep]
        } else {
            set rep [mol repindex $molid [lindex $reps $index]]
        }
        dict set originals [lindex $reps $index] $selection
        mol selupdate $rep $molid [expr {$filter eq "all" ? "off" : "on"}]
        mol modstyle $rep $molid {*}$geometry
        mol modcolor $rep $molid ColorID [lsearch -exact [colorinfo colors] $color]
        incr index
    }
    foreach name [lrange $reps $index end] {
        mol delrep [mol repindex $molid $name] $molid
    }
    set managed($molid) [lrange $reps 0 [expr {$index - 1}]]
    set baseSelections($molid) $originals
    if {![info exists views($molid)]} {set views($molid) All}
    compartment $molid $views($molid)
}

proc ::cndb::structure_changed {array molid operation} {
    variable pending
    variable managed
    variable views
    variable baseSelections
    if {!$::vmd_initialize_structure($molid)} {
        unset -nocomplain pending($molid) managed($molid) views($molid) baseSelections($molid)
    } elseif {![info exists managed($molid)] &&
              [lindex [molinfo $molid get filetype] 0] eq "cndb"} {
        set pending($molid) 1
    }
}

# On synchronous loads VMD creates its default representation just before
# vmd_trajectory_read. On asynchronous loads it may already exist by frame 2.
proc ::cndb::structure_ready {array molid operation} {
    variable pending
    if {![info exists pending($molid)]} {return}
    if {[molinfo $molid get numreps] == 0 || [molinfo $molid get numframes] == 0} {return}
    if {[catch {colorize $molid} reason]} {
        puts stderr "cndb: unable to initialize colors for molecule $molid: $reason"
    }
}

namespace eval ::cndb {
    foreach {event callback} {
        ::vmd_initialize_structure ::cndb::structure_changed
        ::vmd_frame ::cndb::structure_ready
        ::vmd_trajectory_read ::cndb::structure_ready
    } {
        trace remove variable $event write $callback
        trace add variable $event write $callback
    }
    unset event callback
}
