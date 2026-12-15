# ENCODE scale shared by the strip, legend, OpenGL and Tachyon.
namespace eval ::cndb::tracks {
    # Preserve the NDB viewer's original ten sRGB stops, including zero.
    variable green {#ffffff #e2f1e8 #c5e3d2 #a8d5bc #8bc7a6 #6eb990 #51ab7a #349d64 #178f4e #00843d}
    variable defaults [dict create mode Rank min 0 max 9 low #ffffff high #00843d]
}

proc ::cndb::tracks::channels {hex} {
    if {![regexp {^#[0-9a-fA-F]{6}$} $hex]} {error "Choose an RGB color in #RRGGBB form."}
    scan $hex "#%2x%2x%2x" r g b
    return [list $r $g $b]
}

proc ::cndb::tracks::mix {low high t} {
    set rgb [lmap a [channels $low] b [channels $high] {expr {round($a*(1-$t)+$b*$t)}}]
    return [format "#%02x%02x%02x" {*}$rgb]
}

proc ::cndb::tracks::limits {data mode} {
    if {$mode eq "Rank"} {return {0 9}}
    if {$mode ne "Signal"} {error "Choose Rank or Signal."}
    set max 0
    foreach v [dict get $data signals] {if {$v > $max} {set max $v}}
    if {$max == 0} {set max 1}
    return [list 0 $max]
}

proc ::cndb::tracks::mapped {data ramp} {
    variable green
    foreach key {mode low high min max} {set $key [dict get $ramp $key]}
    if {$mode ni {Rank Signal}} {error "Choose Rank or Signal."}
    foreach v [list $min $max] {
        if {![string is double -strict $v] || !($v >= 0 && $v < Inf)} {
            error "Use finite, nonnegative intensity limits."
        }
    }
    if {$min >= $max} {error "Min must be smaller than Max."}
    if {$mode eq "Rank" && $max > 9} {error "The NDB rank range is 0 to 9."}
    channels $low
    channels $high
    set colors {}
    if {$mode eq "Rank"} {
        # Rescale the *colors*, preserving the original NDB ranks and ties.
        set bands [dict get $data levels]
        set base $green
        if {$low ne "#ffffff" || $high ne "#00843d"} {
            set base {}
            for {set i 0} {$i < 10} {incr i} {lappend base [mix $low $high [expr {$i/9.0}]]}
        }
        for {set i 0} {$i < 10} {incr i} {
            set f [expr {9.0*max(0.0,min(1.0,($i-$min)/double($max-$min)))}]
            set a [expr {int($f)}]
            set b [expr {min(9,$a+1)}]
            lappend colors [mix [lindex $base $a] [lindex $base $b] [expr {$f-$a}]]
        }
    } else {
        # Like a B-factor map, normalize the raw peak between the two cutoffs.
        # Bin only for rendering. The exact maximum remains available on hover.
        set bands [lmap v [dict get $data signals] {
            expr {round(31.0*max(0.0,min(1.0,($v-$min)/double($max-$min))))}
        }]
        for {set i 0} {$i < 32} {incr i} {lappend colors [mix $low $high [expr {$i/31.0}]]}
    }
    return [dict merge $data [dict create ramp $ramp colors $colors bands $bands]]
}

proc ::cndb::tracks::setRamp {m mode min max low high} {
    variable active
    if {![info exists active($m)]} {error "Load a track before adjusting its scale."}
    set data $active($m)
    dict set data ramp [dict create mode $mode min [string trim $min] max [string trim $max] \
        low [string tolower $low] high [string tolower $high]]
    overlay $m $data
}
