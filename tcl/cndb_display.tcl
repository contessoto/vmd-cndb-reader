# Display controls used by both resident trajectories and single-frame streams.
namespace eval ::cndb::panel {
    variable style NewTube
    variable colorMode Index
    variable width 1.0
    variable surface AOChalky
    variable scaleName ""
    variable initialized 0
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
    foreach widget {style.newtube style.tube style.beads style.width style.surface
                    colors.index colors.ab colors.subtypes colors.reset colors.fit} {
        $win.body.$widget state [expr {$enabled ? "!disabled" : "disabled"}]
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
    if {$colorMode eq "Track"} {
        ::cndb::tracks::legend $bar $molecule
    } elseif {$colorMode eq "Index"} {
        ttk::label $bar.label -text "VMD color scale"
        ttk::combobox $bar.scale -state readonly -width 11 -textvariable ::cndb::panel::scaleName \
            -values [colorinfo scale methods]
        bind $bar.scale <<ComboboxSelected>> {
            color scale method $::cndb::panel::scaleName
            display update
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
    set style [ttk::frame $b.style]
    grid $style -columnspan 3 -sticky ew -pady {8 0}
    ttk::label $style.title -text Style -width 9 -font TkHeadingFont
    foreach name {NewTube Tube Beads} {
        ttk::radiobutton $style.[string tolower $name] -text $name -value $name \
            -variable ::cndb::panel::style -command ::cndb::panel::applyAppearance
    }
    ttk::label $style.widthlabel -text Width
    ttk::combobox $style.width -textvariable ::cndb::panel::width -width 4 -state readonly \
        -values {0.5 0.75 1.0 1.25 1.5 2.0}
    ttk::label $style.material -text Material
    ttk::combobox $style.surface -textvariable ::cndb::panel::surface -width 11 -state readonly \
        -values [material list] -height 10
    foreach widget [list $style.width $style.surface] {
        bind $widget <<ComboboxSelected>> ::cndb::panel::applyAppearance
    }
    grid columnconfigure $style 3 -weight 1
    grid $style.title $style.newtube $style.tube $style.beads $style.widthlabel $style.width \
        $style.material $style.surface -padx 3 -sticky w
    set colors [ttk::frame $b.colors]
    grid $colors -columnspan 3 -sticky ew -pady {7 0}
    ttk::label $colors.title -text "Color by" -width 9 -font TkHeadingFont
    foreach {mode name} {Index Index AB {A / B} Subtypes Subtypes} {
        ttk::radiobutton $colors.[string tolower $mode] -text $name -value $mode \
            -variable ::cndb::panel::colorMode -command ::cndb::panel::applyAppearance
    }
    ttk::button $colors.fit -text Fit -width 5 -command ::cndb::panel::fit
    ttk::radiobutton $colors.track -text Track -value Track \
        -variable ::cndb::panel::colorMode -command ::cndb::tracks::restore
    ttk::button $colors.reset -text Reset -width 7 -command {::cndb::panel::applyAppearance 1}
    grid columnconfigure $colors 4 -weight 1
    grid $colors.title $colors.index $colors.ab $colors.subtypes $colors.track $colors.fit $colors.reset \
        -padx 3 -sticky w
    ttk::frame $b.legend
    grid $b.legend -columnspan 3 -sticky ew -padx 3 -pady {7 0}
}
