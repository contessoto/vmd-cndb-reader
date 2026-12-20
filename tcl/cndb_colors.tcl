# All rendering choices are local to this molecule. The shared VMD scene
# (including its continuous color scale) is configured separately by the GUI.
namespace eval ::cndb {
    variable compartments {A red3 A1 red3 A2 orange2 B blue2 B1 iceblue B2 blue2 B3 violet B4 cyan3 Other gray}
    variable defaults [dict create style NewTube color Index material AOChalky width 1.0 palette $compartments]
    variable views
    variable pending
    variable managed
    variable settings
    variable model
}

proc ::cndb::selection {key} {
    switch -exact -- $key {
        All {return all}
        A {return "type A A1 A2"}
        B {return "type B B1 B2 B3 B4"}
        Other {return "not (type A A1 A2 B B1 B2 B3 B4)"}
        default {return "type '$key'"}
    }
}

# Use the observed-site mask only on streamed structures. Ordinary molfile
# loads have their own frames and never use the VMD user field as a mask.
proc ::cndb::visibleSelection {m} {
    variable views
    variable model
    set sel [dict get $model($m) mask]
    if {$views($m) ne "All"} {set sel "($sel) and ([selection $views($m)])"}
    return $sel
}

proc ::cndb::compartment {m mode} {
    variable managed
    variable model
    variable views
    if {![info exists managed($m)] || $m ni [molinfo list]} {
        error "No CNDB representations for molecule $m"
    }
    if {$mode ni {All A B Other}} {error "Choose All, A, B or Other"}
    ::cndb::reps::flush $m
    if {[::cndb::reps::isNative $m]} {return}
    set old $views($m)
    if {$old ne $mode} {::cndb::rgb::endMotion $m}
    set views($m) $mode
    # CustomNewTube joins all selected sites. Never pass a sparse set of
    # sites to it as a new backbone, even for a compartment filter.
    if {$old ne $mode && [dict get $::cndb::settings($m) style] eq "NewTube" &&
        [dict get $::cndb::settings($m) color] eq "Index" &&
        ![info exists ::cndb::tracks::active($m)]} {
        draw $m
        return
    }
    set base [visibleSelection $m]
    foreach name $managed($m) subset [dict get $model($m) selections] {
        set rep [mol repindex $m $name]
        if {$rep < 0} {continue}
        set sel $base
        if {$subset ne "all"} {set sel "($base) and ($subset)"}
        ::cndb::reps::edit modselect $rep $m $sel
    }
    ::cndb::rgb::paint $m
}

# A native Tube follows consecutive CA residue numbers, even across chain
# breaks and masked positions. Use a bond-following CPK with matching width
# for interrupted chains. Never alter the underlying residue IDs or topology.
proc ::cndb::geometryInfo {m mask} {
    set sel [atomselect $m all]
    try {
        set n [$sel num]
        set radius [lindex [$sel get radius] 0]
        set types [lsort -unique [$sel get type]]
        set residues [$sel get resid]
        set bonds [$sel getbonds]
        set xyz [$sel get {x y z}]
    } finally {$sel delete}
    set continuous [expr {$n >= 2}]
    set distances {}
    for {set i 1} {$i < $n} {incr i} {
        set prev [expr {$i-1}]
        if {$i ni [lindex $bonds $prev]} {
            set continuous 0
            continue
        }
        if {[lindex $residues $i] != [lindex $residues $prev] + 1} {set continuous 0}
        if {[llength $distances] < 256} {
            set d [veclength [vecsub [lindex $xyz $i] [lindex $xyz $prev]]]
            if {$d > 0} {lappend distances $d}
        }
    }
    # Changing the observation mask can rebuild the topology. Keep the
    # original scale across seeks, including changes of smoothing radius.
    variable spacingByMol
    set spacing 1.0
    if {[info exists spacingByMol($m)]} {
        set spacing $spacingByMol($m)
    } elseif {[llength $distances]} {
        set spacing [lindex [lsort -real $distances] [expr {[llength $distances]/2}]]
    }
    # Retain the unit fallback too if the first frame contains no usable bond.
    set spacingByMol($m) $spacing
    if {$radius <= 0} {set radius 0.5}
    set groups {}
    set subtypes {}
    foreach label $types {
        if {$label in {A A1 A2}} {
            lappend groups A
        } elseif {$label in {B B1 B2 B3 B4}} {
            lappend groups B
        } else {
            set label Other
            lappend groups Other
        }
        lappend subtypes $label
    }
    return [dict create n $n spacing $spacing radius $radius continuous $continuous \
        mask $mask AB [lsort -unique $groups] Subtypes [lsort -unique $subtypes]]
}

proc ::cndb::labels {m} {
    variable model
    variable settings
    set mode [dict get $settings($m) color]
    if {$mode eq "Index"} {return {}}
    return [dict get $model($m) $mode]
}

proc ::cndb::appearance {m args} {
    variable settings
    if {![info exists settings($m)] || $m ni [molinfo list]} {error "No CNDB molecule $m"}
    if {[llength $args] % 2} {error "Expected option and value pairs"}
    ::cndb::reps::flush $m
    set next $settings($m)
    foreach {key value} $args {
        switch -exact -- $key {
            -style {if {$value ni {NewTube Tube Beads}} {error "Choose NewTube, Tube or Beads"}}
            -color {if {$value ni {Index AB Subtypes}} {error "Choose Index, AB or Subtypes"}}
            -material {if {$value ni [material list]} {error "Unknown VMD material"}}
            -width {
                if {![string is double -strict $value] || !($value >= 0.25 && $value <= 3.0)} {
                    error "Width must be between 0.25 and 3"
                }
            }
            default {error "Unknown CNDB appearance option $key"}
        }
        dict set next [string range $key 1 end] $value
    }
    if {([llength $args] && [::cndb::reps::resume $m]) || $next ne $settings($m)} {
        set settings($m) $next
        draw $m
    }
    return $settings($m)
}

# Pick from existing VMD colors. Changing an entry here never redefines a
# global ColorID, which could recolor an unrelated molecule in the scene.
proc ::cndb::paint {m label color} {
    variable settings
    variable compartments
    if {![info exists settings($m)] || ![dict exists $compartments $label] ||
        $color ni [colorinfo colors]} {error "Unknown molecule, compartment or VMD color"}
    dict set settings($m) palette $label $color
    draw $m
}

proc ::cndb::resetAppearance {m} {
    variable settings
    variable defaults
    variable views
    ::cndb::reps::resume $m
    set settings($m) $defaults
    if {"AOChalky" ni [material list]} {dict set settings($m) material Opaque}
    set views($m) All
    draw $m
}

proc ::cndb::draw {m} {
    ::cndb::reps::flush $m
    if {[::cndb::reps::isNative $m]} {return}
    ::cndb::rgb::endMotion $m
    variable model
    variable settings
    variable views
    variable managed
    set cfg $settings($m)
    set mode [dict get $cfg color]
    set material [dict get $cfg material]
    set size [expr {[dict get $cfg width] * [dict get $model($m) spacing]}]
    set atomRadius [dict get $model($m) radius]
    set styles {}
    set local [expr {[info exists ::cndb::tracks::active($m)] ||
        ([dict get $cfg style] eq "NewTube" && $mode ne "Index")}]
    set hidden 0
    if {[dict get $cfg style] eq "Beads"} {
        if {!$local} {lappend styles [list all gray [list Bonds [expr {0.12*$size}] 12]]}
        set shape [list VDW [expr {0.36*$size/$atomRadius}] 24]
    } elseif {[dict get $model($m) continuous]} {
        set shape [list Tube [expr {0.45*$size}] 48]
        if {[dict get $cfg style] eq "NewTube" && [dict get $model($m) n] >= 3 &&
            ($views($m) eq "All" || $local) && ![catch {mol listcustombb $m} backbone]} {
            if {[string trim $backbone] eq "Names of backbones:"} {
                mol custombb $m {CA}
                set backbone [mol listcustombb $m]
            }
            if {[regexp {^Names of backbones:\s+CA\s*$} $backbone]} {
                set shape [list CustomNewTube [expr {0.45*$size}] 12 1 1]
            }
        }
    } else {
        # VMD scales both CPK size parameters by 1/4.
        set shape [list CPK [expr {1.8*$size/$atomRadius}] [expr {1.8*$size}] 24 24]
    }
    dict set model($m) geometry [lindex $shape 0]
    if {$::cndb::panel::smoothView && [lindex $shape 0] eq "CustomNewTube"} {
        set local 1
    }
    if {$local} {
        ::cndb::rgb::prepare $m
        if {[lindex $shape 0] in {VDW CPK}} {
            set width [expr {[lindex $shape 0] eq "VDW" ? 0.12 : 0.40}]
            lappend styles [list all gray [list Bonds [expr {$width*$size}] 16]]
        } else {
            # Preserve the backbone representation for native mesh export.
            # The interactive RGB batch draws the visible curve in its place.
            lappend styles [list all Index $shape]
            set hidden 1
        }
    } else {
        ::cndb::rgb::erase $m
        ::cndb::rgb::forget $m
    }
    if {!$local && $mode eq "Index"} {
        lappend styles [list all Index $shape]
    } elseif {!$local} {
        foreach label [labels $m] {
            if {$mode eq "Subtypes" && $label in {A B}} {
                set subset "type '$label'"
            } else {
                set subset [selection $label]
            }
            lappend styles [list $subset [dict get $cfg palette $label] $shape]
        }
    }

    # VMD renumbers representations. Track names so user-created reps are
    # preserved when changing between a single tube and many colored subtypes.
    set reps {}
    if {[info exists managed($m)]} {
        foreach name $managed($m) {
            if {[mol repindex $m $name] >= 0} {lappend reps $name}
        }
    } elseif {[molinfo $m get numreps] == 1 &&
              [molinfo $m get {{rep 0} {selection 0} {color 0}}] eq {Lines all Name}} {
        lappend reps [mol repname $m 0]
    }
    set i 0
    set selections {}
    foreach style $styles {
        lassign $style subset color geometry
        if {$i == [llength $reps]} {
            set rep [molinfo $m get numreps]
            mol addrep $m
            lappend reps [mol repname $m $rep]
        } else {
            set rep [mol repindex $m [lindex $reps $i]]
        }
        lappend selections $subset
        ::cndb::reps::edit showrep $m $rep [expr {$hidden ? "off" : "on"}]
        ::cndb::reps::edit selupdate $rep $m [expr {[dict get $model($m) mask] eq "all" ? "off" : "on"}]
        ::cndb::reps::edit modstyle $rep $m {*}$geometry
        ::cndb::reps::edit modmaterial $rep $m $material
        if {$color eq "Index"} {
            ::cndb::reps::edit modcolor $rep $m Index
            ::cndb::reps::edit scaleminmax $m $rep 0 [expr {max(1, [dict get $model($m) n]-1)}]
        } else {
            ::cndb::reps::edit modcolor $rep $m ColorID [lsearch -exact [colorinfo colors] $color]
        }
        incr i
    }
    foreach name [lrange $reps $i end] {::cndb::reps::edit delrep [mol repindex $m $name] $m}
    set managed($m) [lrange $reps 0 [expr {$i-1}]]
    if {[info exists ::cndb::radii($m)]} {syncRadius $m}
    dict set model($m) selections $selections
    compartment $m $views($m)
}

proc ::cndb::colorize {m {mask all}} {
    variable settings
    variable defaults
    variable views
    variable model
    variable pending
    unset -nocomplain pending($m)
    if {![info exists settings($m)]} {
        set settings($m) $defaults
        if {"AOChalky" ni [material list]} {dict set settings($m) material Opaque}
        set views($m) All
    }
    set model($m) [geometryInfo $m $mask]
    if {[::cndb::reps::isNative $m]} {
        dict set model($m) geometry Native
    } else {
        draw $m
    }
}

proc ::cndb::structure_changed {array m operation} {
    variable pending
    variable managed
    variable model
    variable settings
    variable views
    if {![info exists ::vmd_initialize_structure($m)] || !$::vmd_initialize_structure($m)} {
        unset -nocomplain ::cndb::spacingByMol($m) ::cndb::pose($m) ::cndb::originalFrames($m)
        unset -nocomplain ::cndb::radii($m) pending($m) managed($m) model($m) settings($m) views($m)
        ::cndb::reps::forget $m
        ::cndb::tracks::forget $m
        ::cndb::rgb::forget $m
        if {$::cndb::panel::smoothView && ![array size managed]} {
            ::cndb::panel::restoreDisplayMode
        }
        if {[info exists ::tk_version]} {::cndb::panel::queueSync $m}
    } elseif {![info exists managed($m)] &&
              [lindex [molinfo $m get filetype] 0] eq "cndb"} {
        set pending($m) 1
    }
}

# The first representation may not exist until the end of a synchronous
# trajectory load. Never refresh the Tk UI inside a structure callback.
proc ::cndb::structure_ready {array m operation} {
    variable pending
    if {![info exists pending($m)]} {
        if {[info exists ::tk_version]} {::cndb::extendAlignment $m}
        ::cndb::rgb::residentFrame $m
        if {[info exists ::tk_version]} {::cndb::panel::queueSync $m}
        return
    }
    if {[molinfo $m get numreps] == 0 || [molinfo $m get numframes] == 0} {return}
    if {[catch {colorize $m} reason]} {
        puts stderr "cndb: unable to initialize colors for molecule $m: $reason"
    } elseif {[info exists ::tk_version]} {
        after idle [list ::cndb::panel::attach $m]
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
