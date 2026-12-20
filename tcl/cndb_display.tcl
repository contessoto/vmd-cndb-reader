# Display controls used by both resident trajectories and single-frame streams.
namespace eval ::cndb::panel {
    variable style NewTube
    variable colorMode Index
    variable width 1.0
    variable surface AOChalky
    variable scaleName ""
    variable scalePending ""
    variable initialized 0
    variable smoothView 0
    variable preferSmooth 1
    variable previousMode ""
}

# VMD's Colors window and Tcl console both log color scale changes. Wait
# until the command has completed before reading the new scale. Several
# changes in one event loop only need a single redraw.
proc ::cndb::panel::scaleChanged {args} {
    variable scalePending
    if {$scalePending eq "" && [string match "color scale *" $::vmd_logfile] &&
        [array size ::cndb::managed]} {
        set scalePending [after idle ::cndb::panel::syncScale]
    }
}

proc ::cndb::panel::syncScale {} {
    variable scaleName
    variable scalePending
    if {$scalePending ne ""} {after cancel $scalePending; set scalePending ""}
    set scaleName [colorinfo scale method]
    foreach m [array names ::cndb::rgb::indexPreview] {
        if {$m ni [molinfo list]} {continue}
        set before $::cndb::rgb::colors($m)
        ::cndb::rgb::prepare $m
        # Playback and movie export already use VMD's native Index colors.
        # The refreshed RGB values will be drawn on pause or restoration.
        if {![info exists ::cndb::rgb::moving($m)] && $before ne $::cndb::rgb::colors($m)} {
            ::cndb::rgb::paint $m
        }
    }
    display update
}

trace remove variable ::vmd_logfile write ::cndb::panel::scaleChanged
trace add variable ::vmd_logfile write ::cndb::panel::scaleChanged

# VMD has one shader mode for the entire display. Never undo a later
# change made in Display > Rendermode by the user.
proc ::cndb::panel::restoreDisplayMode {} {
    variable previousMode
    variable smoothView
    if {$previousMode ne "" && [display get rendermode] eq "GLSL"} {
        display rendermode $previousMode
    }
    set smoothView 0
    set previousMode ""
}

proc ::cndb::panel::supportsSmoothView {} {
    return [expr {![catch {display get rendermodes} modes] && "GLSL" in $modes}]
}

# Apply the preference after firstView has chosen the Index scale. Leave
# unrelated molecules and manually selected display modes alone.
proc ::cndb::panel::defaultSmoothView {} {
    variable smoothView
    variable preferSmooth
    if {!$preferSmooth || $smoothView || ![supportsSmoothView] ||
        [display get rendermode] ni {Normal GLSL}} {return}
    foreach m [molinfo list] {
        if {![info exists ::cndb::managed($m)]} {return}
    }
    set smoothView 1
    smoothScene
}

proc ::cndb::panel::smoothScene {} {
    variable preferSmooth
    variable smoothView
    variable previousMode
    if {[::cndb::movie::busy]} {
        set smoothView [expr {$previousMode ne ""}]
        message "Finish the movie before changing the display mode." 1
        return
    }
    stop
    if {$smoothView} {
        set previousMode [display get rendermode]
        if {[catch {display rendermode GLSL}] || [display get rendermode] ne "GLSL"} {
            set smoothView 0
            set previousMode ""
            message "GLSL is unavailable on this display." 1
            return
        }
    } else {
        restoreDisplayMode
    }
    set preferSmooth $smoothView
    foreach m [array names ::cndb::managed] {
        if {$m in [molinfo list] && ![::cndb::reps::isNative $m] && [dict get $::cndb::model($m) geometry] eq "CustomNewTube"} {
            ::cndb::draw $m
        }
    }
    display update
}

proc ::cndb::panel::fit {} {
    variable molecule
    if {$molecule < 0} {return}
    display resetview
    if {[llength [molinfo list]] == 1} {scale by 1.6}
}

# VMD has only one continuous color scale and one camera per scene. Apply
# defaults once to a new scene, never override a mixed scene or a custom scale.
proc ::cndb::panel::firstView {} {
    variable initialized
    if {$initialized || [llength [molinfo list]] != 1} {return}
    set initialized 1
    if {[colorinfo scale method] eq "RWB" && "CET_R2" in [colorinfo scale methods]} {
        color scale method CET_R2
    }
    if {[colorinfo category Display Background] eq "black" &&
        [axes location] eq "LowerLeft" && [display get projection] eq "Perspective"} {
        color Display Background white
        axes location Off
        display projection Orthographic
        display depthcue off
        fit
    }
}

proc ::cndb::panel::applyAppearance {{reset 0}} {
    variable molecule
    variable style
    variable colorMode
    variable width
    variable surface
    if {$molecule < 0} {return}
    if {[catch {
        set requested $colorMode
        if {$colorMode eq "Track"} {
            set requested [dict get [::cndb::appearance $molecule] color]
        }
        if {$reset || $colorMode ne "Track"} {
            ::cndb::tracks::clear $molecule [expr {!$reset}]
        }
        if {$reset} {
            ::cndb::resetAppearance $molecule
        } else {
            ::cndb::appearance $molecule -style $style -color $requested \
                -width $width -material $surface
        }
        syncAppearance
        refresh [currentStats]
        display update
    } reason]} {
        if {$molecule ni [molinfo list]} {release}
        message $reason 1
    }
}

proc ::cndb::panel::syncAppearance {} {
    variable molecule
    variable style
    variable colorMode
    variable width
    variable surface
    variable scaleName
    variable view
    variable win
    set enabled [expr {$molecule >= 0}]
    if {$enabled} {
        set cfg [::cndb::appearance $molecule]
        set style [dict get $cfg style]
        set colorMode [dict get $cfg color]
        if {[info exists ::cndb::tracks::active($molecule)]} {set colorMode Track}
        set width [dict get $cfg width]
        set surface [dict get $cfg material]
        set scaleName [colorinfo scale method]
        set view $::cndb::views($molecule)
    }
    foreach widget {colors.style
                    colors.index colors.ab colors.subtypes colors.reset colors.fit} {
        $win.body.$widget state [expr {$enabled ? "!disabled" : "disabled"}]
    }
    if {[::cndb::reps::isNative $molecule]} {
        set colorMode VMD
        $win.body.colors.style state disabled
    }
    set track [expr {[info exists ::cndb::tracks::active($molecule)] ||
                     [info exists ::cndb::tracks::previous($molecule)]}]
    $win.body.colors.track state [expr {$enabled && $track ? "!disabled" : "disabled"}]
    legend
}

proc ::cndb::panel::swatch {color} {
    set icon ::cndb::panel::chip_$color
    if {$icon ni [image names]} {image create photo $icon -width 13 -height 13}
    set rgb [lmap value [colorinfo rgb $color] {expr {round(255 * max(0,min(1,$value)))}}]
    $icon put [format "#%02x%02x%02x" {*}$rgb] -to 0 0 13 13
    return $icon
}

proc ::cndb::panel::chooseColor {button label color} {
    variable molecule
    if {$molecule < 0} {return}
    ::cndb::paint $molecule $label $color
    $button configure -image [swatch $color]
    display update
}

proc ::cndb::panel::legend {} {
    variable win
    variable molecule
    variable colorMode
    variable scaleName
    set bar $win.body.legend
    foreach child [winfo children $bar] {destroy $child}
    ::cndb::tracks::syncRamp
    if {$molecule < 0} {return}
    if {$colorMode eq "VMD"} {
        ttk::label $bar.notice -text "VMD controls the representation"
        ttk::button $bar.back -text "Return to CNDB" -command ::cndb::panel::returnToReader
        pack $bar.notice $bar.back -side left -padx {0 10}
    } elseif {$colorMode eq "Track"} {
        ::cndb::tracks::legend $bar $molecule
    } elseif {$colorMode eq "Index"} {
        ttk::label $bar.label -text "VMD color scale"
        ttk::combobox $bar.scale -state readonly -width 11 -textvariable ::cndb::panel::scaleName \
            -values [colorinfo scale methods]
        bind $bar.scale <<ComboboxSelected>> {
            color scale method $::cndb::panel::scaleName
            ::cndb::panel::syncScale
        }
        ttk::label $bar.scope -text "Applies to the whole scene"
        pack $bar.label $bar.scale $bar.scope -side left -padx {0 8}
    } else {
        set palette [dict get [::cndb::appearance $molecule] palette]
        set row $bar
        set i 0
        foreach label [::cndb::labels $molecule] {
            if {$i % 7 == 0} {
                set row [ttk::frame $bar.row$i]
                pack $row -side top -anchor w
            }
            set btn $row.c$label
            set sw [swatch [dict get $palette $label]]
            ttk::menubutton $btn -text $label -image $sw -compound left -menu $btn.menu \
                -width [expr {$label eq "Other" ? 6 : 3}]
            set menu [menu $btn.menu -tearoff 0]
            foreach name [colorinfo colors] {
                $menu add command -label $name -image [swatch $name] -compound left \
                    -command [list ::cndb::panel::chooseColor $btn $label $name]
            }
            pack $btn -side left -padx {0 2}
            incr i
        }
    }
}

proc ::cndb::panel::displayControls {b} {
    set colors [ttk::frame $b.colors]
    grid $colors -columnspan 3 -sticky ew -pady {7 0}
    ttk::label $colors.title -text "Color by" -width 9 -font TkHeadingFont
    foreach {mode name} {Index Index AB {A / B} Subtypes Subtypes} {
        ttk::radiobutton $colors.[string tolower $mode] -text $name -value $mode \
            -variable ::cndb::panel::colorMode -command ::cndb::panel::applyAppearance
    }
    # Track geometry belongs to the reader, so keep its overrides in one menu.
    set m $colors.style.menu
    ttk::menubutton $colors.style -text Style -menu $m
    menu $m -tearoff 0
    foreach name {NewTube Tube Beads} {
        $m add radiobutton -label $name -value $name -variable ::cndb::panel::style -command ::cndb::panel::applyAppearance
    }
    $m add separator
    foreach {key label choices} [list width Width {0.5 0.75 1.0 1.25 1.5 2.0} surface Material [material list]] {
        $m add cascade -label $label -menu [menu $m.$key -tearoff 0]
        foreach value $choices {
            $m.$key add radiobutton -label $value -value $value -variable ::cndb::panel::$key -command ::cndb::panel::applyAppearance
        }
    }
    if {[supportsSmoothView]} {
        $m add separator
        $m add checkbutton -label "Smooth view (GLSL, whole scene)" \
            -variable ::cndb::panel::smoothView -command ::cndb::panel::smoothScene
    }
    ttk::button $colors.fit -text Fit -width 5 -command ::cndb::panel::fit
    ttk::radiobutton $colors.track -text Track -value Track \
        -variable ::cndb::panel::colorMode -command ::cndb::tracks::restore
    ttk::button $colors.reset -text Reset -width 7 -command {::cndb::panel::applyAppearance 1}
    grid columnconfigure $colors 4 -weight 1
    grid $colors.title $colors.index $colors.ab $colors.subtypes $colors.track $colors.style $colors.fit $colors.reset \
        -padx 3 -sticky w
    ttk::frame $b.legend
    grid $b.legend -columnspan 3 -sticky ew -padx 3 -pady {7 0}
}
