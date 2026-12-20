namespace eval ::cndb::render {}

# NewTube sweeps polygons along a spline. On a bend tighter than the tube
# radius, adjacent rings can fold through one another. For opaque backbones
# use the union of round-ended segments instead. Only edit our private
# Tachyon file, after VMD has applied all camera and molecule transforms.

proc ::cndb::render::tubeTargets {} {
    set targets {}
    foreach m [molinfo list] {
        if {![info exists ::cndb::managed($m)] || [::cndb::reps::isNative $m] || ![molinfo $m get drawn] ||
            $::cndb::views($m) ne "All" ||
            [dict get $::cndb::model($m) geometry] ne "CustomNewTube"} {continue}
        set rep [mol repindex $m [lindex $::cndb::managed($m) 0]]
        if {$rep < 0} {continue}
        set shape [lindex [molinfo $m get [list [list rep $rep]]] 0]
        if {[lindex $shape 0] ne "CustomNewTube" || [lrange $shape 2 end] ne {12 1 1}} {continue}
        dict set targets [format {# Mol[%d] Rep[%d] CustomNewTube} $m $rep] [molinfo $m get numatoms]
    }
    return $targets
}

# Drop nearly collinear subdivisions only within a single color. Bound the
# centerline error to 0.3% of the radius, including the inside of hairpins.
proc ::cndb::render::canJoin {points i j tolerance} {
    set a [lindex $points $i]
    set v [vecsub [lindex $points $j] $a]
    set vv [vecdot $v $v]
    if {$vv < 1e-20} {return 0}
    for {set k [expr {$i+1}]} {$k < $j} {incr k} {
        set u [vecsub [lindex $points $k] $a]
        set t [expr {[vecdot $u $v]/double($vv)}]
        if {$t < 0 || $t > 1 || [veclength [vecsub $u [vecscale $t $v]]] > $tolerance} {return 0}
    }
    return 1
}

proc ::cndb::render::roundMesh {in out n} {
    set rings [expr {14*$n+1}]
    if {[gets $in] ne "VertexArray  Numverts [expr {12*$rings}]" ||
        [gets $in] ne "" || [gets $in] ne "Coords"} {return 0}
    set points {}
    set radius 0
    for {set i 0} {$i < $rings} {incr i} {
        # Opposite vertices on VMD's 12-sided cross section.
        set a [gets $in]
        for {set k 0} {$k < 5} {incr k} {gets $in}
        set b [gets $in]
        for {set k 0} {$k < 5} {incr k} {gets $in}
        if {[llength $a] != 3 || [llength $b] != 3} {return 0}
        set r [expr {0.5*[veclength [vecsub $a $b]]}]
        # A transported normal can collapse at a sharp reversal. The
        # center is still valid, so use the intact rings' shared radius.
        if {$r > 0 && $radius == 0} {set radius $r}
        lappend points [vecscale 0.5 [vecadd $a $b]]
    }
    if {$radius == 0} {return 0}
    while {[gets $in line] >= 0 && $line ne "Colors"} {
        if {$line eq "End_VertexArray"} {return 0}
    }
    set colors {}
    for {set i 0} {$i < $rings} {incr i} {
        set color [gets $in]
        for {set k 1} {$k < 12} {incr k} {
            if {[gets $in] ne $color} {return 0}
        }
        lappend colors $color
    }
    if {[gets $in] ne "Texture"} {return 0}
    set lighting [gets $in]
    if {![regexp { Opacity 1(\.0+)?$} $lighting] ||
        ![regexp {^(.* Color )[^ ]+ [^ ]+ [^ ]+( TexFunc 0)$} [gets $in] -> pre post]} {return 0}
    set strips 0
    while {[gets $in line] >= 0 && $line ne "End_VertexArray"} {
        if {$line eq ""} {continue}
        if {$line ne "TriStrip 26" || [gets $in indices] < 0} {return 0}
        incr strips
    }
    if {$line ne "End_VertexArray" || $strips != $rings-1} {return 0}

    set tolerance [expr {0.003*$radius}]
    set i 0
    while {$i < $rings} {
        set point [lindex $points $i]
        set color [lindex $colors $i]
        set surface "Rad $radius\nTexture\n$lighting\n$pre$color$post\n"
        if {$i && [veclength [vecsub $point $last]] > 1e-8*$radius} {
            puts $out "FCylinder\n  Base $last\n  Apex $point\n  $surface"
        }
        puts $out "Sphere\n  Center $point\n  $surface"
        set last $point
        set j [expr {$i+1}]
        while {$j+1 < $rings && $j-$i < 6 && [lindex $colors $j] eq $color &&
               [lindex $colors [expr {$j+1}]] eq $color &&
               [canJoin $points $i [expr {$j+1}] $tolerance]} {incr j}
        set i $j
    }
    return 1
}

proc ::cndb::render::roundTubes {scene} {
    set targets [tubeTargets]
    if {![dict size $targets]} {return}
    set in [::open $scene rb]
    try {
        set out [file tempfile stage [file join [file dirname $scene] rounded.dat]]
        fconfigure $out -translation binary
        while {[gets $in line] >= 0} {
            puts $out $line
            if {![dict exists $targets $line]} {continue}
            set offset [tell $in]
            # Preserve unknown mesh layouts, transparent surfaces and sparse
            # selections exactly as exported by the host.
            if {![roundMesh $in $out [dict get $targets $line]]} {
                ::seek $in $offset
            }
            dict unset targets $line
            if {![dict size $targets]} {
                fcopy $in $out
                break
            }
        }
        ::close $in
        unset in
        ::close $out
        unset out
        file rename -force -- $stage $scene
        unset stage
    } finally {
        if {[info exists in]} {catch {::close $in}}
        if {[info exists out]} {catch {::close $out}}
        if {[info exists stage]} {catch {file delete -- $stage}}
    }
}
