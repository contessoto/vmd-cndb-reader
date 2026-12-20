# A spheretube accepts RGB triples directly. Its graphics objects belong to
# the source molecule and follow its transforms, visibility and lifetime.
# VMD 2.0b1 uses the last graphics material for the entire molecule's
# graphics display list. A trailing Opaque command overrides the track
# itself, both for the still batch and for the playback markers.
namespace eval ::cndb::rgb {
    variable indexPreview
    variable handles
    variable colors
    variable current
    variable moving
    variable motionStyle
    variable settle
    variable backbone
    variable markers
    variable selection
}

proc ::cndb::rgb::cancelSettle {m} {
    variable settle
    if {[info exists settle($m)]} {
        after cancel $settle($m)
        unset settle($m)
    }
}

proc ::cndb::rgb::forget {m} {
    cancelSettle $m
    foreach key {markers selection motionStyle moving backbone handles colors current indexPreview} {
        unset -nocomplain [namespace current]::${key}($m)
    }
}

proc ::cndb::rgb::erase {m} {
    variable handles
    if {![info exists handles($m)]} {return}
    lassign $handles($m) mat batch
    unset handles($m)
    if {![graphics $m exists $batch]} {return}
    # VMD 2.0b1 can free a deleted spheretube's buffers twice on a later
    # deletion. Replace it with a non-owning command before removing it.
    graphics $m replace $batch
    graphics $m color white
    foreach id [list $batch $mat] {graphics $m delete $id}
}

# VMD 2.0b1 retains the temporary XYZ, radius and RGB arrays on each
# successful graphics spheretube call. Animate the existing native backbone
# and individual signal markers instead. No palette entries or atom fields
# are reserved, and a molecule keeps just its original managed rep.
proc ::cndb::rgb::clearMarkers {m} {
    variable moving
    variable markers
    variable selection
    unset -nocomplain markers($m) selection($m)
    if {[info exists moving($m)]} {
        foreach id $moving($m) {graphics $m delete $id}
        unset moving($m)
    }
}

proc ::cndb::rgb::endMotion {m} {
    variable backbone
    cancelSettle $m
    clearMarkers $m
    if {[info exists backbone($m)]} {
        set rep [mol repindex $m $backbone($m)]
        if {$rep >= 0} {
            ::cndb::reps::edit showrep $m $rep off
            ::cndb::reps::edit modcolor $rep $m Index
        }
        unset backbone($m)
    }
}

# Use an existing VMD color during motion. Encode the normalized signal
# above the backbone by cross-sectional area, with the same clipping as
# the RGB ramp. Rank retains ties and Signal uses the original float values.
proc ::cndb::rgb::motionStyles {m} {
    variable colors
    if {![info exists ::cndb::tracks::active($m)]} {
        set names {}
        foreach name [colorinfo colors] {dict set names [colorinfo rgb $name] $name}
        return [lmap rgb $colors($m) {list [dict get $names $rgb] 1.1}]
    }
    set data $::cndb::tracks::active($m)
    set ramp [dict get $data ramp]
    lassign [::cndb::tracks::channels [dict get $ramp high]] r g b
    set scale [expr {max(1.0,$r,$g,$b)}]
    # Use the current palette read-only. Consider both RGB distance and
    # relative channel strengths so dark peaks do not become neutral gray.
    set best Inf
    set limit [colorinfo max]
    for {set i 0} {$i < $limit} {incr i} {
        lassign [colorinfo rgb $i] x y z
        set v [expr {max(1.0/255,$x,$y,$z)}]
        set dist [expr {($x-$r/255.0)**2+($y-$g/255.0)**2+($z-$b/255.0)**2+
              0.25*(($x/$v-$r/$scale)**2+($y/$v-$g/$scale)**2+($z/$v-$b/$scale)**2)}]
        if {$dist < $best} {set best $dist; set hue $i}
    }
    set min [dict get $ramp min]
    set span [expr {double([dict get $ramp max])-$min}]
    set key [expr {[dict get $ramp mode] eq "Rank" ? "levels" : "signals"}]
    return [lmap value [dict get $data $key] {
        set t [expr {min(1.0,max(0.0,($value-$min)/$span))}]
        if {$t == 0} {list white 0} else {list $hue [expr {sqrt(1.0+1.4*$t)}]}
    }]
}

proc ::cndb::rgb::motion {m visible geometry radius material} {
    cancelSettle $m
    variable motionStyle
    variable moving
    variable current
    variable backbone
    variable selection
    variable markers
    # Index already has the right colors on the native backbone. Keep it
    # visible throughout playback without allocating any signal markers.
    if {[info exists ::cndb::rgb::indexPreview($m)]} {
        if {![info exists backbone($m)]} {
            set name [lindex $::cndb::managed($m) 0]
            set rep [mol repindex $m $name]
            if {$rep < 0} {return}
            erase $m
            set backbone($m) $name
            set moving($m) {}
            ::cndb::reps::edit showrep $m $rep on
        }
        set current($m) [molinfo $m get frame]
        return
    }
    if {![info exists motionStyle($m)]} {set motionStyle($m) [motionStyles $m]}
    erase $m
    set ids [$visible get index]
    set tube [expr {$geometry in {CustomNewTube Tube} && [$visible num] == [molinfo $m get numatoms]}]
    if {[info exists backbone($m)] && !$tube} {endMotion $m}
    if {$tube && ![info exists backbone($m)]} {
        set name [lindex $::cndb::managed($m) 0]
        set rep [mol repindex $m $name]
        if {$rep < 0} {return}
        set backbone($m) $name
        ::cndb::reps::edit modcolor $rep $m ColorID [lsearch -exact [colorinfo colors] white]
        ::cndb::reps::edit showrep $m $rep on
    }
    # Reuse primitive IDs for the entire run, even with user graphics present.
    # Rebuild only on a selection, style or mask change.
    set reuse [expr {[info exists selection($m)] && $selection($m) eq $ids &&
        [graphics $m exists [lindex $moving($m) 0]]}]
    if {!$reuse} {
        clearMarkers $m
        set moving($m) [list [graphics $m material $material]]
        set markers($m) {}
    }
    set coords [::cndb::displayXYZ $m $visible]
    set end [expr {[llength $coords]-1}]
    set last ""
    set pos 0
    foreach idx $ids xyz $coords {
        lassign [lindex $motionStyle($m) $idx] color factor
        if {$factor == 0} {
            if {$tube} {continue}
            set factor 1.0
        }
        if {!$reuse && $last ne $color} {
            lappend moving($m) [graphics $m color $color]
            set last $color
        }
        if {$tube && $geometry eq "CustomNewTube"} {
            # Cubic B-spline at this site's knot with clamped endpoints.
            set xyz [vecscale [expr {1.0/6}] [vecadd [lindex $coords [expr {max(0,$idx-1)}]] \
                [vecscale 4.0 $xyz] [lindex $coords [expr {min($end,$idx+1)}]]]]
        }
        if {$reuse} {graphics $m replace [lindex $markers($m) $pos]}
        set id [graphics $m sphere $xyz radius [expr {$radius*$factor}] resolution 12]
        if {!$reuse} {lappend moving($m) $id; lappend markers($m) $id}
        incr pos
    }
    if {!$reuse} {
        set selection($m) $ids
    }
    set current($m) [molinfo $m get frame]
}

proc ::cndb::rgb::restoreStill {m} {
    variable moving
    variable motionStyle
    cancelSettle $m
    unset -nocomplain motionStyle($m)
    if {[info exists moving($m)] && $m in [molinfo list]} {
        paint $m still
        display update
        if {[info exists ::tk_version] && $::cndb::panel::molecule == $m &&
            [string match "Playback preview*" $::cndb::panel::status]} {
            ::cndb::panel::message ""
        }
    }
}

proc ::cndb::rgb::paint {m {mode auto}} {
    ::cndb::reps::flush $m
    variable colors
    variable handles
    variable current
    if {![info exists colors($m)]} {return}
    # Export consecutive frames directly from the native mesh. Repaint once
    # when the panel restores the original frame, including after cancellation.
    if {[::cndb::movie::usingMesh $m] && [meshRep $m] >= 0} {return}
    # A Tcl script may switch scales and seek, pause or export before the
    # idle callback runs. Read the new colors before drawing that preview.
    if {$::cndb::panel::scalePending ne "" && [info exists ::cndb::rgb::indexPreview($m)]} {
        prepare $m
    }
    set model $::cndb::model($m)
    set cfg $::cndb::settings($m)
    set geometry [dict get $model geometry]
    set smooth [expr {$::cndb::panel::smoothView && $geometry eq "CustomNewTube"}]
    set resolution [expr {$smooth ? 18 : 12}]
    set size [expr {[dict get $model spacing]*[dict get $cfg width]}]
    set all [atomselect $m all]
    set visible [atomselect $m [::cndb::visibleSelection $m]]
    try {
        if {![$visible num]} {erase $m; endMotion $m; set current($m) [molinfo $m get frame]; return}
        if {$mode eq "motion" || ($mode eq "auto" && $::cndb::panel::playing && $::cndb::panel::molecule == $m)} {
            set radius [expr {($geometry eq "VDW" ? 0.36 : 0.45)*$size}]
            motion $m $visible $geometry $radius [dict get $cfg material]
            return
        }
        endMotion $m
        set ids [$visible get index]
        set count [$all num]
        set rgb $colors($m)
        if {$geometry in {CustomNewTube Tube}} {
            if {[$visible num] != $count} {
                set rgb [lrepeat $count {}]
                foreach i $ids {lset rgb $i [lindex $colors($m) $i]}
            }
            set samples [expr {min(24,max(4,int(($smooth ? 24 : 12)/[dict get $cfg width])),1000000/$count)}]
            lassign [::cndb::_curve [::cndb::displayXYZ $m $all] $rgb $samples] xyz rgb
            set radius [expr {0.45*$size}]
        } else {
            set xyz [::cndb::displayXYZ $m $visible]
            set rgb [lmap i $ids {lindex $colors($m) $i}]
            set radius [expr {($geometry eq "VDW" ? 0.36 : 0.45)*$size}]
        }
    } finally {
        $visible delete
        $all delete
    }
    set material [dict get $cfg material]
    if {[info exists handles($m)] && [graphics $m exists [lindex $handles($m) 1]]} {
        lassign $handles($m) mat batch
        graphics $m replace $mat
        graphics $m material $material
        graphics $m replace $batch
    } else {
        set mat [graphics $m material $material]
    }
    set batch [graphics $m spheretube $xyz radii [lrepeat [llength $xyz] $radius] colors $rgb drawtubes 0 resolution $resolution]
    set handles($m) [list $mat $batch]
    set current($m) [molinfo $m get frame]
}

proc ::cndb::rgb::residentFrame {m} {
    variable current
    variable settle
    if {[info exists current($m)] && ![info exists ::cndb::streams($m)] &&
        $m in [molinfo list] && [molinfo $m get frame] != $current($m)} {
        if {[info exists ::tk_version] && ![::cndb::movie::busy] &&
            !($::cndb::panel::playing && $::cndb::panel::molecule == $m)} {
            paint $m motion
            set settle($m) [after 350 [list ::cndb::rgb::restoreStill $m]]
        } else {
            paint $m
        }
    }
}

proc ::cndb::rgb::prepare {m} {
    variable indexPreview
    unset -nocomplain indexPreview($m)
    variable motionStyle
    unset -nocomplain motionStyle($m)
    variable colors
    set cfg $::cndb::settings($m)
    if {[info exists ::cndb::tracks::active($m)]} {
        set track $::cndb::tracks::active($m)
        set palette [lmap hex [dict get $track colors] {
            lmap v [::cndb::tracks::channels $hex] {expr {$v/255.0}}
        }]
        set colors($m) [lmap band [dict get $track bands] {lindex $palette $band}]
    } elseif {[dict get $cfg color] eq "Index"} {
        # Read VMD's current scale without assigning any shared color IDs.
        set first [colorinfo num]
        set span [expr {[colorinfo max]-1-$first}]
        set n [molinfo $m get numatoms]
        set colors($m) {}
        for {set i 0} {$i < $n} {incr i} {
            lappend colors($m) [colorinfo rgb [expr {$first+int(double($i)*$span/($n-1))}]]
        }
        set indexPreview($m) 1
    } else {
        set palette {}
        dict for {name c} [dict get $cfg palette] {dict set palette $name [colorinfo rgb $c]}
        set sel [atomselect $m all]
        try {set types [$sel get type]} finally {$sel delete}
        set colors($m) [lmap type $types {
            if {![dict exists $palette $type]} {set type Other}
            if {[dict get $cfg color] eq "AB" && $type ne "Other"} {set type [string index $type 0]}
            dict get $palette $type
        }]
    }
}

# Only use an intact backbone. CustomNewTube connects across selection gaps.
proc ::cndb::rgb::meshRep {m} {
    variable colors
    if {[::cndb::reps::isNative $m] || ![info exists colors($m)] || $::cndb::views($m) ne "All" ||
        [dict get $::cndb::model($m) geometry] ne "CustomNewTube"} {return -1}
    set rep [mol repindex $m [lindex $::cndb::managed($m) 0]]
    if {$rep < 0} {return -1}
    set shape [lindex [molinfo $m get [list [list rep $rep]]] 0]
    if {[lindex $shape 0] ne "CustomNewTube" || [lrange $shape 2 end] ne {12 1 1}} {return -1}
    return $rep
}

# VMD 2.0b1 emits 12 vertices per ring, 14 rings per site, plus the
# end ring. Match its half-interval color boundaries at the two ends.
# Check the exact layout before touching a private Tachyon scene. Never
# replace any other representation's colors, geometry, normals or lighting.
proc ::cndb::rgb::colorMesh {scene targets} {
    variable colors
    set f [::open $scene r+]
    try {
        fconfigure $f -translation binary
        while {[dict size $targets] && [gets $f line] >= 0} {
            if {![dict exists $targets $line]} {continue}
            set m [dict get $targets $line]
            dict unset targets $line
            set n [llength $colors($m)]
            set vertices [expr {12*(14*$n+1)}]
            if {[gets $f] ne "VertexArray  Numverts $vertices"} {error "Unexpected NewTube mesh for $m"}
            while {[gets $f header] >= 0 && $header ne "Colors"} {
                if {$header eq "End_VertexArray"} {break}
            }
            if {$header ne "Colors"} {error "No NewTube colors for $m"}
            set offset [tell $f]
            ::seek $f [expr {$offset + 18*$vertices}]
            if {[gets $f] ne "Texture"} {error "Unexpected NewTube color format for $m"}
            ::seek $f $offset
            set i 0
            foreach rgb $colors($m) {
                set row [format "%.3f %.3f %.3f\n" {*}$rgb]
                if {[string length $row] != 18} {error "Invalid NewTube color"}
                set rings [expr {$i == 0 ? 21 : ($i == $n-1 ? 8 : 14)}]
                puts -nonewline $f [string repeat $row [expr {12*$rings}]]
                incr i
            }
            flush $f
        }
        if {[dict size $targets]} {error "Missing NewTube mesh in Tachyon export"}
    } finally {::close $f}
}

proc ::cndb::rgb::exportScene {scene} {
    foreach m [array names ::cndb::reps::pending] {::cndb::reps::flush $m}
    variable colors
    variable moving
    # A native VMD animation may have stopped less than 350 ms ago.
    foreach m [array names moving] {restoreStill $m}
    set targets {}
    try {
        foreach m [array names colors] {
            if {![molinfo $m get drawn]} {continue}
            set rep [meshRep $m]
            if {$rep < 0} {continue}
            dict set targets [format {# Mol[%d] Rep[%d] CustomNewTube} $m $rep] $m
            # All visible backbones use the same rounded mesh as Snapshot.
            # Static molecules stay at their frame. A gap can recreate the
            # preview during a movie, so check the actual rep each time.
            if {[info exists moving($m)]} {endMotion $m}
            erase $m
            if {![mol showrep $m $rep]} {::cndb::reps::edit showrep $m $rep on}
        }
        display update
        ::render Tachyon $scene
    } finally {
        dict for {key m} $targets {
            if {[::cndb::movie::busy]} {set ::cndb::movie::job(mesh,$m) 1; continue}
            restoreMesh $m
        }
        if {[dict size $targets]} {display update}
    }
    # Native Index already uses VMD's exact palette and scale in Tachyon.
    dict for {key m} $targets {
        if {[info exists ::cndb::rgb::indexPreview($m)]} {dict unset targets $key}
    }
    if {[dict size $targets]} {colorMesh $scene $targets}
}

proc ::cndb::rgb::restoreMesh {m} {
    if {$m ni [molinfo list]} {return}
    set rep [meshRep $m]
    if {$rep >= 0} {
        ::cndb::reps::edit showrep $m $rep off
        paint $m
    }
}
