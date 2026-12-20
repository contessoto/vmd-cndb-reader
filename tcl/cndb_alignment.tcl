namespace eval ::cndb {
    variable pose
    variable originalFrames
}

# Streamed fits run in the reader. Resident trajectories use the same
# routine on native float buffers so VMD's own playback, representations,
# and smoothrep see the fit before any temporal averaging.
proc ::cndb::alignment {m {mode ""} {reference 0}} {
    variable managed
    variable streams
    variable infoByMol
    variable pose
    set old [expr {[info exists pose($m)] ? $pose($m) : {Original 0}}]
    if {$mode eq ""} {return $old}
    if {![info exists managed($m)] || $m ni [molinfo list]} {error "Open a chromosome first."}
    if {$mode ni {Original {Center of mass} RMSD}} {error "Choose Original, Center of mass or RMSD."}
    if {$mode eq "Original"} {set reference 0}
    set count [expr {[info exists streams($m)] ? [dict get $infoByMol($m) frames] : [molinfo $m get numframes]}]
    if {![regexp {^[0-9]+$} $reference] || [scan $reference %lld ref] != 1 || $ref >= $count} {
        error "Choose a reference between 0 and [expr {$count-1}]."
    }
    set next [list $mode $ref]
    if {$next eq $old} {return $old}
    if {[::cndb::movie::busy]} {error "Finish the movie before changing alignment."}
    if {[info exists streams($m)]} {
        set pose($m) $next
        try {
            frame $m [dict get $infoByMol($m) position]
        } on error {msg opts} {
            set pose($m) $old
            return -options $opts $msg
        }
    } else {
        alignResident $m $count $old $next
        set pose($m) $next
        ::cndb::rgb::paint $m
        display update
    }
    return $next
}

proc ::cndb::posedBytes {frames i pose} {
    lassign $pose mode ref
    if {$mode eq "Original"} {return [lindex $frames $i]}
    return [_align $mode [lindex $frames $i] [lindex $frames $ref]]
}

# Preserve exact, unmodified bytes rather than undoing rotations with
# another floating point transform. Never overwrite intervening atom edits.
proc ::cndb::alignResident {m count old next} {
    variable originalFrames
    if {[molinfo top] == $m} {animate pause}
    if {[info exists originalFrames($m)]} {
        set frames $originalFrames($m)
        if {[llength $frames] != $count} {error "Frame count changed during alignment. Reopen the source."}
        for {set i 0} {$i < $count} {incr i} {
            if {![string equal [gettimestep $m $i] [posedBytes $frames $i $old]]} {
                error "Frame $i was edited outside the reader. Save edits or reopen the source to realign."
            }
        }
    } else {
        if {12 * [molinfo $m get numatoms] * $count > 256*1024*1024} {
            error "The reversible alignment copy exceeds 256 MiB. Open in the CNDB panel for streaming."
        }
        set frames {}
        for {set i 0} {$i < $count} {incr i} {lappend frames [gettimestep $m $i]}
    }
    try {
        for {set i 0} {$i < $count} {incr i} {
            rawtimestep $m [posedBytes $frames $i $next] -frame $i
        }
    } on error {msg opts} {
        for {set j 0} {$j < $i} {incr j} {rawtimestep $m [posedBytes $frames $j $old] -frame $j}
        return -options $opts "Frame $i: $msg"
    }
    if {[lindex $next 0] eq "Original"} {
        unset -nocomplain originalFrames($m)
    } else {
        set originalFrames($m) $frames
    }
}

namespace eval ::cndb::panel {
    variable alignMode Original
    variable reference 0
}

proc ::cndb::panel::alignmentControls {avg} {
    ttk::label $avg.fit -text Align
    ttk::combobox $avg.mode -state readonly -width 13 -values {Original {Center of mass} RMSD} \
        -textvariable ::cndb::panel::alignMode
    ttk::label $avg.refLabel -text Ref
    ttk::entry $avg.ref -width 5 -justify right -textvariable ::cndb::panel::reference
    bind $avg.mode <<ComboboxSelected>> ::cndb::panel::commitAverage
    bind $avg.ref <Return> ::cndb::panel::commitAverage
    bind $avg.ref <FocusOut> ::cndb::panel::commitAverage
    bind $avg.radius <FocusOut> ::cndb::panel::commitAverage
    pack $avg.fit -side left -padx {12 4}
    pack $avg.mode $avg.refLabel $avg.ref -side left -padx 2
}
