# Let VMD's Graphical Representations editor operate on the real molecule.
# The RGB preview is a graphics object, not a representation. Mirror the
# edits it can draw and hand other edits back to VMD for this molecule only.
namespace eval ::cndb::reps {
    variable writing 0
    variable pending
    variable changes
    variable native
    variable saved
}

proc ::cndb::reps::edit {args} {
    variable writing
    incr writing
    try {mol {*}$args} finally {incr writing -1}
}

proc ::cndb::reps::isNative {m} {
    variable native
    return [info exists native($m)]
}

proc ::cndb::reps::forget {m} {
    variable pending
    variable changes
    variable native
    variable saved
    if {[info exists pending($m)]} {after cancel $pending($m)}
    unset -nocomplain pending($m) changes($m) native($m) saved($m)
}

# The VMD log is text, including arbitrary selection strings. Never evaluate
# it. Capture stable representation names because deletion renumbers rows.
proc ::cndb::reps::event {args} {
    variable writing
    variable pending
    variable changes
    variable saved
    if {$writing || ![string match "mol *" $::vmd_logfile]} {return}
    if {[regexp {^mol (modmaterial|modstyle|modcolor|modselect|delrep|selupdate|colupdate) ([0-9]+) ([0-9]+)( |$)} $::vmd_logfile -> op rep m]} {
        # These commands put the representation before the molecule.
    } elseif {![regexp {^mol (showrep|scaleminmax|drawframes|showperiodic|numperiodic) ([0-9]+) ([0-9]+) } $::vmd_logfile -> op m rep]} {
        return
    }
    if {![info exists ::cndb::managed($m)]} {return}
    if {$op eq "delrep"} {
        # The row has already gone. Check for missing names at idle.
        set name ""
    } elseif {[catch {mol repname $m $rep} name] ||
              ($name ni $::cndb::managed($m) &&
               (![info exists saved($m)] || ![dict exists $saved($m) $name]))} {
        return
    }
    dict set changes($m) $name $op 1
    if {![info exists pending($m)]} {
        set pending($m) [after idle [list ::cndb::reps::flush $m]]
    }
}

trace remove variable ::vmd_logfile write ::cndb::reps::event
trace add variable ::vmd_logfile write ::cndb::reps::event

proc ::cndb::reps::panelActive {m} {
    return [expr {[info exists ::tk_version] && $::cndb::panel::molecule == $m &&
                  [winfo exists $::cndb::panel::win.body.colors]}]
}

proc ::cndb::reps::refresh {m} {
    if {[panelActive $m] && !$::cndb::tools::busy} {
        ::cndb::panel::syncAppearance
        ::cndb::panel::refresh [::cndb::panel::currentStats]
    }
    display update
}

# A material change need not allocate another spheretube. Update the
# material command already attached to the still curve or playback markers.
proc ::cndb::reps::material {m value} {
    dict set ::cndb::settings($m) material $value
    if {[panelActive $m]} {set ::cndb::panel::surface $value}
    foreach arrayName {handles moving} {
        upvar #0 ::cndb::rgb::$arrayName ids
        if {![info exists ids($m)] || ![llength $ids($m)]} {continue}
        set id [lindex $ids($m) 0]
        if {[graphics $m exists $id]} {
            graphics $m replace $id
            graphics $m material $value
        }
    }
}

proc ::cndb::reps::flush {m} {
    variable pending
    variable changes
    variable native
    if {![info exists pending($m)]} {return}
    after cancel $pending($m)
    set events $changes($m)
    unset pending($m) changes($m)
    if {![info exists ::cndb::managed($m)] || $m ni [molinfo list]} {return}
    variable saved
    if {[info exists saved($m)]} {
        # Editing a parked row in Graphics is also a way back to VMD.
        dict for {name edits} $events {
            if {![dict exists $saved($m) $name]} {continue}
            set rep [mol repindex $m $name]
            if {$rep < 0} {continue}
            dict set saved($m) $name [expr {![dict exists $edits showrep] || [mol showrep $m $rep]}]
            activate $m
            return
        }
    }
    set names $::cndb::managed($m)
    set custom 0
    set resized 0
    foreach name $names {
        set rep [mol repindex $m $name]
        if {$rep < 0} {set custom 1; continue}
        if {![dict exists $events $name]} {continue}
        set edits [dict get $events $name]
        if {[llength $names] != 1} {set custom 1; continue}
        lassign [molinfo $m get [list [list material $rep] [list rep $rep]]] surface shape
        if {[dict exists $edits modmaterial]} {
            material $m $surface
            dict unset edits modmaterial
        }
        # A radius-only edit preserves the track and the shader. Resolution,
        # spline options and arbitrary VMD styles use VMD's own geometry.
        if {[dict exists $edits modstyle] && ![isNative $m]} {
            set geometry [dict get $::cndb::model($m) geometry]
            if {[lindex $shape 0] eq $geometry &&
                (($geometry eq "CustomNewTube" && [lrange $shape 2 end] eq "12 1 1") ||
                 ($geometry eq "Tube" && [lrange $shape 2 end] eq "48"))} {
                set width [expr {[lindex $shape 1]/(0.45*[dict get $::cndb::model($m) spacing])}]
                if {$width >= 0.25 && $width <= 3.0} {
                    dict set ::cndb::settings($m) width $width
                    if {[panelActive $m]} {set ::cndb::panel::width $width}
                    set resized 1
                    dict unset edits modstyle
                }
            }
        }
        if {[dict size $edits]} {set custom 1}
    }
    if {$custom && ![isNative $m]} {
        activate $m $events
    } elseif {$custom} {
        set native($m) 1
    } elseif {$resized} {
        ::cndb::rgb::paint $m
    }
    display update
}

# Only the reader's display commands are removed. Never call endMotion
# here: it would overwrite the user's latest color and visibility edits.
proc ::cndb::reps::activate {m {events {}}} {
    variable native
    variable saved
    if {[isNative $m]} {return}
    set names $::cndb::managed($m)
    set hidden [expr {[info exists ::cndb::rgb::colors($m)] &&
        [dict get $::cndb::model($m) geometry] in {CustomNewTube Tube}}]
    if {[info exists ::cndb::rgb::backbone($m)] && ![info exists ::cndb::rgb::indexPreview($m)]} {
        set name $::cndb::rgb::backbone($m)
        set rep [mol repindex $m $name]
        if {$rep >= 0 && ![dict exists $events $name modcolor]} {edit modcolor $rep $m Index}
    }
    ::cndb::rgb::clearMarkers $m
    ::cndb::rgb::erase $m
    ::cndb::rgb::forget $m
    set native($m) [expr {[dict size $events] > 0}]
    if {!$native($m) && [info exists saved($m)]} {
        # Restore the user's actual VMD reps, including settings unknown
        # to the reader. Discard only our temporary CNDB representations.
        set kept {}
        dict for {name visible} $saved($m) {
            set rep [mol repindex $m $name]
            if {$rep < 0} {continue}
            edit showrep $m $rep $visible
            lappend kept $name
        }
        unset saved($m)
        if {[llength $kept]} {
            foreach name $names {
                set rep [mol repindex $m $name]
                if {$rep >= 0} {edit delrep $rep $m}
            }
            set ::cndb::managed($m) $kept
            set native($m) 1
            if {[info exists ::cndb::radii($m)]} {::cndb::syncRadius $m}
            refresh $m
            return
        }
    }
    if {[info exists saved($m)]} {
        # The user customized a second row directly. Keep the earlier VMD
        # rows hidden and addressable instead of losing their identities.
        foreach name [dict keys $saved($m)] {
            if {[mol repindex $m $name] >= 0} {lappend ::cndb::managed($m) $name}
        }
        unset saved($m)
    }
    # A Bonds-only proxy would lose isolated sites. A filtered NewTube
    # would bridge excluded runs. Use the actual bonds for these cases
    # unless the user chose their own representation in Graphics.
    if {!$native($m) && [llength $names] == 1 &&
        ([dict get $::cndb::model($m) geometry] in {VDW CPK} ||
         ($hidden && $::cndb::views($m) ne "All"))} {
        set rep [mol repindex $m [lindex $names 0]]
        if {$rep >= 0} {
            set size [expr {[dict get $::cndb::model($m) spacing]*[dict get $::cndb::settings($m) width]}]
            set radius [dict get $::cndb::model($m) radius]
            edit modstyle $rep $m CPK [expr {1.8*$size/$radius}] [expr {1.8*$size}] 24 24
            edit modcolor $rep $m Index
        }
    }
    if {$hidden} {
        foreach name $names {
            set rep [mol repindex $m $name]
            if {$rep >= 0 && ![dict exists $events $name showrep]} {edit showrep $m $rep on}
        }
    }
    refresh $m
}

# Keep customized native representations intact and hidden while the
# reader displays a track. Unrelated user representations never participate.
proc ::cndb::reps::resume {m} {
    variable native
    variable saved
    flush $m
    if {![isNative $m]} {return 0}
    if {$native($m)} {
        set saved($m) {}
        foreach name $::cndb::managed($m) {
            set rep [mol repindex $m $name]
            if {$rep < 0} {continue}
            dict set saved($m) $name [mol showrep $m $rep]
            edit showrep $m $rep off
        }
        set ::cndb::managed($m) {}
    }
    unset native($m)
    return 1
}

proc ::cndb::panel::editInVMD {} {
    variable molecule
    if {$molecule < 0 || $::cndb::tools::busy} {return}
    stop
    ::cndb::reps::flush $molecule
    ::cndb::reps::activate $molecule
    mol top $molecule
    # VMD 2 integrates Graphics into the main window.
    if {"graphics" in [menu list]} {menu graphics on} else {menu main on}
}

proc ::cndb::panel::returnToReader {} {
    variable molecule
    if {$molecule >= 0 && [::cndb::reps::resume $molecule]} {
        ::cndb::draw $molecule
        ::cndb::reps::refresh $molecule
    }
}
