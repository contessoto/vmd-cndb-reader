# Loaded by Cndb_Init from the built-in molfile reader. All I/O is native.
namespace eval ::cndb {
    variable streams
    variable infoByMol
}

proc ::cndb::inspect {path} {
    return [lsort -dictionary [_source inspect $path]]
}

proc ::cndb::open {path args} {
    variable streams
    variable infoByMol
    if {[llength $args] && ([llength $args] != 2 || [lindex $args 0] ne "-trajectory")} {
        error "Usage: ::cndb::open path ?-trajectory name?"
    }
    set reader [_source open $path [lindex $args 1]]
    set m -1
    try {
        set structure [$reader structure]
        set m [mol new atoms [dict get $structure total]]
        animate dup $m
        set sel [atomselect $m all]
        try {
            $sel set name CA
            $sel set resname CHR
            $sel set {type resid chain segid beta occupancy} [dict get $structure sites]
            $sel set mass 1.0
            $sel set radius 0.5
        } finally {
            $sel delete
        }
        set streams($m) $reader
        set infoByMol($m) [dict remove $structure sites genomic]
        set ::cndb::tracks::origin($m) [list $path [lindex $args 1]]
        set ::cndb::tracks::positions($m) [dict get $structure genomic]
        frame $m 0
        mol reanalyze $m
        colorize $m {user > 0.5}
        mol rename $m "CNDB [file tail [lindex [split $path ?] 0]] [lindex $args 1]"
        return $m
    } on error {reason options} {
        unset -nocomplain streams($m) infoByMol($m)
        catch {$reader close}
        if {![array size streams]} {_source release}
        if {$m >= 0} {catch {mol delete $m}}
        return -options $options $reason
    }
}

proc ::cndb::frame {m pos {fromPanel 0}} {
    variable streams
    variable infoByMol
    variable pose
    if {![info exists streams($m)] || $m ni [molinfo list]} {error "CNDB session is closed"}
    ::cndb::reps::flush $m
    # Validate and fetch the entire requested frame before editing the view.
    set radius [expr {[info exists ::cndb::radii($m)] ? $::cndb::radii($m) : 0}]
    set data [$streams($m) frame $pos $radius {*}[alignment $m]]
    # An empty opener defers the panel's default until the first visible
    # frame, which may be reached during export. Resolve it before drawing
    # or fitting the camera, without unlocking alignment edits mid-movie.
    if {$fromPanel && ![info exists pose($m)] && [dict get $infoByMol($m) frames] > 1 &&
        [dict get $data observed]} {
        set ref [dict get $data position]
        if {[dict exists $infoByMol($m) firstObserved]} {set ref [dict get $infoByMol($m) firstObserved]}
        # A raw frame already matches itself. A window must be fitted
        # before averaging, even at the reference position.
        if {$radius || $ref != [dict get $data position]} {
            set data [$streams($m) frame $pos $radius {Center of mass} $ref]
        }
        set pose($m) [list {Center of mass} $ref]
    }
    set total [dict get $infoByMol($m) total]
    set complete [expr {[dict get $data observed] == $total}]
    set redraw [expr {[dict exists $infoByMol($m) observed] &&
                     $complete != ([dict get $infoByMol($m) observed] == $total)}]
    set sel [atomselect $m all]
    try {
        $sel set {x y z user} [dict get $data values]
        $sel setbonds [dict get $data bonds]
    } finally {
        $sel delete
    }
    dict set infoByMol($m) position [dict get $data position]
    dict set infoByMol($m) frame_id [dict get $data frame_id]
    dict set infoByMol($m) observed [dict get $data observed]
    # An empty first frame has no bounding box or backbone length. Fit once,
    # as soon as there are measurements, then preserve the user's camera.
    if {[dict get $data observed] > 0 && ![dict exists $infoByMol($m) fitted]} {
        set redraw 1
        if {[llength [molinfo list]] == 1} {display resetview}
        dict set infoByMol($m) fitted 1
        dict set infoByMol($m) firstObserved [dict get $data position]
    }
    # Only cross the Tube/CPK boundary when the presence of gaps changes.
    if {$redraw && [info exists ::cndb::managed($m)]} {
        colorize $m {user > 0.5}
    } else {
        ::cndb::rgb::paint $m
    }
    display update
    return [dict get $data frame_id]
}

proc ::cndb::stats {m} {
    variable streams
    variable infoByMol
    if {![info exists streams($m)]} {error "CNDB session is closed"}
    return [dict merge $infoByMol($m) [$streams($m) stats]]
}

proc ::cndb::close {m} {
    variable streams
    variable infoByMol
    if {![info exists streams($m)]} {return}
    $streams($m) close
    unset streams($m) infoByMol($m)
    if {![array size streams]} {_source release}
}

proc ::cndb::cleanup {array m operation} {
    if {![info exists ::vmd_initialize_structure($m)] || !$::vmd_initialize_structure($m)} {
        ::cndb::close $m
    }
}
trace add variable ::vmd_initialize_structure write ::cndb::cleanup
