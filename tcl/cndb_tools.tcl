# Extra pages share the active molecule, navigation and appearance controls.
namespace eval ::cndb::tools {
    variable current Source
    variable selected Source
    variable sourceWidgets {}
    variable width 1000
    variable height 1000
    variable sky 1.3
    variable aa 12
    variable first 0
    variable last 0
    variable stride 1
    variable newRange 1
    variable fps 24
    variable mp4 0
    variable outputMode dat
    variable imageType TGA
    variable busy 0
    variable progress ""
    variable disabled {}
}

proc ::cndb::tools::page {name} {
    variable current
    variable sourceWidgets
    set b $::cndb::panel::win.body
    if {$current eq "Source" && $name ne "Source"} {
        set sourceWidgets {}
        foreach key {encode ndb source browse inspect label groups open pair} {
            set widget $b.$key
            if {[winfo manager $widget] eq "grid"} {lappend sourceWidgets $widget}
        }
        foreach widget $sourceWidgets {grid remove $widget}
    }
    grid remove $b.tracks $b.output
    if {$name eq "Source"} {
        if {$current ne "Source"} {foreach widget $sourceWidgets {grid $widget}}
    } elseif {$name eq "Tracks"} {
        grid $b.tracks
    } else {
        set w $b.output
        if {$name eq "Movie"} {
            variable newRange
            if {$newRange} {
                variable first
                variable last
                set first $::cndb::panel::position
                set last [expr {min($first+23,$::cndb::panel::last)}]
                set newRange 0
            }
            grid $w.range
            $w.title configure -text "Movie output"
            grid configure $w.title -columnspan 1
            foreach choice {dat images both} {grid $w.$choice}
            movieFormat
        } else {
            grid remove $w.range $w.actions.mp4 $w.actions.format $w.actions.note $w.dat $w.images $w.both
            $w.title configure -text "Tachyon  ·  Full Shade  ·  Size in pixels"
            grid configure $w.title -columnspan 4
            $w.actions.go configure -text "Save PNG…"
            $w.actions.go state !disabled
        }
        grid $w
    }
    set current $name
    set ::cndb::tools::selected $name
}

proc ::cndb::tools::movieFormat {} {
    variable outputMode
    variable imageType
    set w $::cndb::panel::win.body.output
    set r $w.actions
    if {$outputMode eq "dat"} {
        grid remove $r.mp4 $r.format $w.range.lfps $w.range.fps
        grid $r.note
        $r.go configure -text "Export .dat only…"
    } else {
        grid remove $r.note
        foreach widget [list $r.format $r.mp4 $w.range.lfps $w.range.fps] {grid $widget}
        set suffix [expr {$outputMode eq "both" ? " + .dat" : ""}]
        $r.go configure -text "Export $imageType$suffix…"
    }
}

proc ::cndb::tools::sync {} {
    variable first
    variable last
    variable stride
    variable progress
    set b $::cndb::panel::win.body
    set enabled [expr {$::cndb::panel::molecule >= 0}]
    if {!$enabled} {page Source}
    foreach tab {Tracks Snapshot Movie} {
        $b.title.[string tolower $tab] state [expr {$enabled ? "!disabled" : "disabled"}]
    }
    set progress ""
    set ::cndb::tools::newRange 1
    set first $::cndb::panel::position
    set last [expr {min($first+23,$::cndb::panel::last)}]
    set stride 1
    ::cndb::tracks::sync
}

proc ::cndb::tools::lockNavigation {} {
    set b $::cndb::panel::win.body
    foreach key {release seek nav.previous nav.next nav.play nav.entry nav.go avg.radius avg.mode avg.ref
                 views.all views.a views.b views.other views.vmd} {
        $b.$key state disabled
    }
}

proc ::cndb::tools::disable {w} {
    variable disabled
    foreach child [winfo children $w] {
        if {[winfo class $child] eq "TFrame"} {
            disable $child
        } elseif {[winfo class $child] in {TButton TMenubutton TCombobox TRadiobutton TEntry TSpinbox TScale TCheckbutton}
                  && [winfo name $child] ne "cancel" && [$child instate !disabled]} {
            lappend disabled $child
            $child state disabled
        }
    }
}

proc ::cndb::tools::done {success msg} {
    variable busy
    variable current
    variable disabled
    variable progress
    set b $::cndb::panel::win.body
    set busy 0
    if {![winfo exists $b]} {return}
    foreach widget $disabled {if {[winfo exists $widget]} {$widget state !disabled}}
    set disabled {}
    $b.output.actions.cancel state disabled
    set progress ""
    if {$::cndb::panel::molecule >= 0} {
        ::cndb::panel::syncAppearance
        ::cndb::panel::refresh [::cndb::panel::currentStats]
    }
    if {$success && $current eq "Snapshot"} {set msg "Saved $msg"}
    ::cndb::panel::message $msg [expr {!$success}]
}

proc ::cndb::tools::cancel {} {
    variable progress
    set progress "Cancelling…"
    if {[::cndb::movie::busy]} {::cndb::movie::cancel} else {::cndb::render::cancel}
}

proc ::cndb::tools::save {{path ""}} {
    variable busy
    variable current
    variable width
    variable height
    variable sky
    variable aa
    variable first
    variable last
    variable stride
    variable fps
    variable mp4
    variable outputMode
    variable imageType
    variable progress
    set win $::cndb::panel::win
    if {$busy || $::cndb::panel::molecule < 0} {return}
    if {![::cndb::panel::commitAverage]} {return}
    ::cndb::panel::stop
    ::cndb::rgb::restoreStill $::cndb::panel::molecule
    if {$::cndb::panel::resident && [molinfo top] == $::cndb::panel::molecule} {animate pause}
    if {[catch {::cndb::render::validate $width $height $sky $aa} why]} {
        ::cndb::panel::message $why 1
        return
    }
    if {$path eq ""} {
        if {$current eq "Movie"} {
            set path [tk_chooseDirectory -parent $win -title "Save movie frames in a new folder"]
        } else {
            set path [tk_getSaveFile -parent $win -defaultextension .png \
                -initialfile "CNDB-frame-$::cndb::panel::position.png" -filetypes {{PNG {.png}}}]
        }
        if {$path eq ""} {return}
    }
    set progress [expr {$current eq "Movie" && $outputMode eq "dat" ? "Preparing Tachyon scenes…" : "Rendering $width × $height…"}]
    set busy 1
    disable $win.body
    $win.body.output.actions.cancel state !disabled
    ::cndb::panel::message ""
    if {[catch {
        if {$current eq "Movie"} {
            set output [::cndb::movie::start $path $first $last $stride $fps $width $height $sky $aa \
                $mp4 {set ::cndb::tools::progress} ::cndb::tools::done [expr {$outputMode eq "dat"}] [expr {$outputMode eq "both"}] $imageType]
        } else {
            set output $path
            ::cndb::render::start $path $width $height $sky $aa ::cndb::tools::done
        }
    } why]} {done 0 $why; return}
    return $output
}

proc ::cndb::tools::build {b} {
    variable current
    variable mp4
    set current Source
    foreach key {Source Tracks Snapshot Movie} {
        ttk::radiobutton $b.title.[string tolower $key] -text $key -value $key \
            -variable ::cndb::tools::selected \
            -command [list ::cndb::tools::page $key]
        pack $b.title.[string tolower $key] -side left -padx {0 9}
    }
    ::cndb::tracks::build [ttk::frame $b.tracks]
    set w [ttk::frame $b.output]
    foreach frame [list $b.tracks $w] {
        grid $frame -row 1 -rowspan 3 -column 0 -columnspan 3 -sticky ew -padx {0 5} -pady {5 0}
        grid remove $frame
    }
    ttk::label $w.title -text "Tachyon  ·  Full Shade  ·  Size in pixels" -font TkHeadingFont
    foreach {mode label} {dat {Tachyon .dat only} images {Images only} both {Images + .dat}} {
        ttk::radiobutton $w.$mode -text $label -variable ::cndb::tools::outputMode -value $mode \
            -command ::cndb::tools::movieFormat
    }
    grid $w.title $w.dat $w.images $w.both -sticky w -pady {0 5}
    grid columnconfigure $w {0 1 2 3} -weight 1
    foreach row {quality range actions} {
        ttk::frame $w.$row
        grid $w.$row -columnspan 4 -sticky ew -pady 2
    }
    foreach {row items} {quality {width Width 6 height Height 6 sky {Auto Skylight} 4 aa AA 4}
                          range {first First 6 last Last 6 stride Step 4 fps {Movie FPS} 4}} {
        set r $w.$row
        set i 0
        foreach {key label size} $items {
            ttk::label $r.l$key -text $label
            ttk::entry $r.$key -width $size -justify right -textvariable ::cndb::tools::$key
            grid $r.l$key -row 0 -column $i -sticky w -padx 3
            grid $r.$key -row 0 -column [expr {$i+1}] -sticky ew -padx 3
            incr i 2
            grid columnconfigure $r [expr {$i-1}] -weight 1
        }
    }
    set r $w.actions
    set mp4 [expr {[::cndb::movie::encoder] ne ""}]
    ttk::label $r.note -text "One scene per frame. No rendering."
    ttk::combobox $r.format -state readonly -values {TGA BMP PPM PNG} -width 5 \
        -textvariable ::cndb::tools::imageType
    bind $r.format <<ComboboxSelected>> ::cndb::tools::movieFormat
    ttk::checkbutton $r.mp4 -text "Also MP4" -variable ::cndb::tools::mp4
    if {!$mp4} {$r.mp4 configure -text "MP4 unavailable" -state disabled}
    ttk::label $r.status -textvariable ::cndb::tools::progress -wraplength 214
    ttk::button $r.cancel -text Cancel -state disabled -command ::cndb::tools::cancel
    ttk::button $r.go -command ::cndb::tools::save
    grid columnconfigure $r 2 -weight 1
    grid $r.format $r.mp4 $r.status $r.cancel $r.go -sticky ew -padx 2
    grid $r.note -row 0 -column 0 -columnspan 2 -sticky w
    grid remove $r.note
}
