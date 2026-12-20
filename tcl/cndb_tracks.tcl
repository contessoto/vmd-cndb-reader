# One signal per bead, independent of frame, representation, and VMD's
# single-precision beta/occupancy fields. Never overwrite user fields.
namespace eval ::cndb::tracks {
    variable active
    variable previous
    variable origin
    variable positions
    variable cache
    variable chromosome ""
    variable options {}
    variable assay ChIP-seq
    variable summary ""
    variable context ""
    variable selected ""
    variable format Auto
}

proc ::cndb::tracks::forget {m} {
    variable origin
    variable positions
    variable active
    variable cache
    variable previous
    unset -nocomplain origin($m) positions($m) active($m) cache($m)
    unset -nocomplain previous($m)
}

proc ::cndb::tracks::metadata {m} {
    variable origin
    if {[info exists origin($m)]} {
        lassign $origin($m) path group
    } else {
        set path [lindex [molinfo $m get filename] 0 0]
        set group ""
    }
    set chr ""
    if {![regexp -nocase {(?:^|_)(chr[0-9XYM]+)$} $group -> chr]} {
        regexp -nocase {(?:^|[_.-])(chr[0-9XYM]+)(?:[_.-]|$)} [file tail $path] -> chr
    }
    set result [dict create chr $chr choices {} context "Local track  ·  Use the same genome assembly as the model."]
    if {$chr eq ""} {return $result}
    ::cndb::catalog::init
    set valid 0
    if {[regexp {^GM12878-chr[0-9XY]+-500-frames\.cndb$} [file tail $path]] &&
        ([file isfile $path] || $path eq "https://ndb.rice.edu/d/Mello_etal_2026_GM12878_500-frames/[file tail $path]")} {
        regsub {^chr0+([1-9])$} $chr {chr\1} chr
        dict set result chr $chr
        set id GM12878-hg19
        dict set result context "GM12878  ·  hg19  ·  $chr"
        set valid 1
    } elseif {![regexp {^(ENCFF[A-Z0-9]+)\.cndb$} [file tail $path] -> id]} {
        return $result
    }
    if {![info exists ::cndb::catalog::rows($id)]} {return $result}
    foreach line $::cndb::catalog::rows($id) {
        lassign [split $line "\t"] kind file a b c d e provenance
        if {$kind eq "M"} {
            if {$path ne $b && ![file isfile $path]} {continue}
            dict set result context "$d  ·  $c  ·  $id  ·  $chr"
            set valid 1
        } elseif {$valid && $kind in {P R A}} {
            set suffix [expr {$provenance eq "related" || $kind eq "A" ? "related" : "input"}]
            dict set result choices "$a  ·  $c  ·  $b  ·  $suffix" [list $a $c $d $e $kind]
        }
    }
    return $result
}

proc ::cndb::tracks::intervals {m} {
    variable positions
    if {![info exists positions($m)]} {
        set path [lindex [molinfo $m get filename] 0 0]
        if {![file isfile $path]} {error "Reopen the source to read its genomic intervals."}
        set r [::cndb::_source open $path ""]
        try {set positions($m) [dict get [$r structure] genomic]} finally {
            $r close
            if {![array size ::cndb::streams]} {::cndb::_source release}
        }
    }
    if {[llength $positions($m)] != [molinfo $m get numatoms]} {
        error "This model has no matching genomic intervals. No coordinates were inferred."
    }
    set sel [atomselect $m all]
    try {
        if {[llength [lsort -unique [$sel get {chain segid}]]] > 1} {
            error "Choose a single chromosome before mapping a track."
        }
    } finally {$sel delete}
    return $positions($m)
}

proc ::cndb::tracks::fetch {m label} {
    variable cache
    set meta [metadata $m]
    set chr [dict get $meta chr]
    lassign [dict get $meta choices $label] target file size url kind
    if {[info exists cache($m)] && [dict exists $cache($m) $file]} {
        return [dict get $cache($m) $file]
    }
    set coords [intervals $m]
    if {$kind eq "R"} {
        set result [::cndb::_track [list $url $size] $chr $coords bigwig]
    } else {
        set blob [::cndb::_peakdata $url $size]
        set f [file tempfile path cndb.bed.gz]
        try {
            fconfigure $f -translation binary
            puts -nonewline $f $blob
            ::close $f
            set result [::cndb::_track $path $chr $coords peaks]
        } finally {
            catch {::close $f}
            file delete -- $path
        }
    }
    dict set result label "$target  ·  $file"
    dict set result chr $chr
    # Cache only the most recent maps and never share them across molecules.
    if {[info exists cache($m)] && [dict size $cache($m)] >= 4} {
        dict unset cache($m) [lindex [dict keys $cache($m)] 0]
    }
    dict set cache($m) $file $result
    return $result
}

proc ::cndb::tracks::local {m path chr format} {
    if {[string trim $chr] eq ""} {error "Enter the chromosome for the local track."}
    set fixed [dict get [metadata $m] chr]
    if {$fixed ne "" && ![string equal -nocase $fixed $chr]} {
        error "Use the model chromosome $fixed for this track."
    }
    set result [::cndb::_track $path $chr [intervals $m] $format]
    dict set result label [file tail $path]
    dict set result chr $chr
    return $result
}

proc ::cndb::tracks::overlay {m result} {
    variable active
    variable defaults
    if {[llength [dict get $result levels]] != [molinfo $m get numatoms] ||
        [llength [dict get $result signals]] != [molinfo $m get numatoms]} {
        error "Signal and molecule sizes differ."
    }
    set ramp $defaults
    if {[dict exists $result ramp]} {
        set ramp [dict get $result ramp]
    } elseif {[info exists active($m)]} {
        set ramp [dict get $active($m) ramp]
        if {[dict get $ramp mode] eq "Signal"} {
            lassign [limits $result Signal] min max
            dict set ramp min $min
            dict set ramp max $max
        }
    }
    if {[info exists active($m)]} {set previous $active($m)}
    set active($m) [mapped $result $ramp]
    set resumed [::cndb::reps::resume $m]
    try {
        ::cndb::draw $m
    } on error {why opts} {
        unset active($m)
        if {[info exists previous]} {set active($m) $previous}
        ::cndb::draw $m
        return -options $opts $why
    }
    if {$resumed} {::cndb::reps::refresh $m}
    display update
}

proc ::cndb::tracks::clear {m {remember 0}} {
    variable active
    variable previous
    if {!$remember} {unset -nocomplain previous($m)}
    if {![info exists active($m)]} {return}
    if {$remember} {set previous($m) $active($m)}
    unset active($m)
    ::cndb::draw $m
    display update
    if {[info exists ::tk_version] && $m == $::cndb::panel::molecule} {
        ::cndb::panel::syncAppearance
        plot
    }
}

proc ::cndb::tracks::restore {} {
    variable active
    variable previous
    set m $::cndb::panel::molecule
    if {[info exists active($m)] && [::cndb::reps::resume $m]} {
        ::cndb::draw $m
        ::cndb::reps::refresh $m
    }
    if {![info exists active($m)] && [info exists previous($m)]} {
        overlay $m $previous($m)
        unset previous($m)
    }
    ::cndb::panel::syncAppearance
    plot
}

proc ::cndb::tracks::sync {} {
    variable options
    variable context
    variable chromosome
    variable selected
    variable active
    set m $::cndb::panel::molecule
    set w $::cndb::panel::win.body.tracks
    $w.find delete 0 end
    set options {}
    set context ""
    set chromosome ""
    if {$m >= 0} {
        set meta [metadata $m]
        set options [dict get $meta choices]
        set chromosome [dict get $meta chr]
        set context [dict get $meta context]
    }
    variable assay
    set assays {}
    foreach {name code} {ChIP-seq P RNA-seq R ATAC-seq A} {
        if {[lsearch -index 4 [dict values $options] $code] >= 0} {lappend assays $name}
    }
    $w.assay configure -values $assays -state [expr {[llength $assays] ? "readonly" : "disabled"}]
    if {$assay ni $assays} {set assay [lindex $assays 0]}
    filterAssay
    $w.local.chr configure -state [expr {$chromosome eq "" ? "normal" : "readonly"}]
    plot
}

proc ::cndb::tracks::filterAssay {} {
    variable assay
    variable options
    variable selected
    variable active
    set w $::cndb::panel::win.body.tracks
    set m $::cndb::panel::molecule
    set labels {}
    set codes {ChIP-seq P RNA-seq R ATAC-seq A}
    set query [string tolower [string trim [$w.find get]]]
    dict for {label entry} $options {
        if {$query ne "" && [string first $query [string tolower $label]] < 0} {continue}
        if {[lindex $entry 4] eq [dict get $codes $assay]} {
            lappend labels $label
        }
    }
    set labels [lsort -dictionary $labels]
    set hints {
        {} {}
        ChIP-seq {Peak signal · related files may differ in treatment or donor}
        RNA-seq {Unique reads by strand · maximum absolute coverage}
        ATAC-seq {Same biosample term and assembly · check treatment and donor in ENCODE}
    }
    $w.hint configure -text [dict get $hints $assay]
    set selected [lindex $labels 0]
    if {[info exists active($m)]} {
        foreach label $labels {
            if {[string first [dict get $active($m) label] $label] == 0} {set selected $label; break}
        }
    }
    if {[llength $labels]} {
        $w.choice configure -values $labels -state readonly
        $w.load state !disabled
    } else {
        set selected "No matching ENCODE tracks"
        $w.choice configure -values {} -state disabled
        $w.load state disabled
    }
}

# Column seven has different meanings in BED and narrowPeak/broadPeak.
# Choose from the current filename, never the previously opened file.
proc ::cndb::tracks::localKind {path choice} {
    variable catalog
    switch -- $choice {
        BED {return bed}
        Peaks {return peaks}
        bedGraph {return bedgraph}
        Auto {}
        default {error "Choose Auto, BED, Peaks or bedGraph."}
    }
    set name [regsub -nocase {\.gz$} [file tail $path] ""]
    if {[regexp -nocase {\.(narrowPeak|broadPeak)$} $name]} {return peaks}
    if {[regexp -nocase {\.bedGraph$} $name]} {return bedgraph}
    # ENCODE distributes peaks as accession.bed.gz. Only infer the
    # signal column for known peak accessions in the bundled catalog.
    if {[regexp -nocase {^(ENCFF[0-9]{3}[A-Z]{3})\.bed$} $name -> id]} {
        set key [string toupper $id]
        if {[regexp -line [format {^[PA]\t[^\t]+\t[^\t]+\t[^\t]+\t%s\t} $key] $catalog]} {
            return peaks
        }
        error "Unknown ENCODE track. Choose BED for score or Peaks for signalValue."
    }
    if {[regexp -nocase {\.bed([5-9]|1[012])?$} $name]} {return bed}
    error "Choose BED, Peaks or bedGraph for this filename."
}

proc ::cndb::tracks::load {{path ""}} {
    variable chromosome
    variable selected
    variable format
    set m $::cndb::panel::molecule
    ::cndb::panel::stop
    if {[catch {
        if {$path eq ""} {
            ::cndb::panel::message "Loading $selected from ENCODE…"
            set data [fetch $m $selected]
        } else {
            set kind [localKind $path $format]
            set format Auto
            set data [local $m $path [string trim $chromosome] $kind]
        }
        overlay $m $data
        unset -nocomplain ::cndb::tracks::previous($m)
        ::cndb::panel::syncAppearance
        plot
        ::cndb::panel::message ""
    } why]} {::cndb::panel::message $why 1}
}

proc ::cndb::tracks::browse {} {
    set path [tk_getOpenFile -parent $::cndb::panel::win -title "Open genomic track" \
        -filetypes {{{1D tracks} {.bed .bedGraph .bedgraph .narrowPeak .broadPeak .gz}} {{All files} *}}]
    if {$path ne ""} {
        load $path
    }
}

# Each active molecule carries its own limits and endpoint colors.
proc ::cndb::tracks::syncRamp {} {
    variable active
    variable mode
    variable lower
    variable upper
    set m $::cndb::panel::molecule
    set w $::cndb::panel::win.body.tracks.range
    if {![info exists active($m)] || [::cndb::reps::isNative $m]} {grid remove $w; return}
    set ramp [dict get $active($m) ramp]
    set mode [dict get $ramp mode]
    set lower [dict get $ramp min]
    set upper [dict get $ramp max]
    grid $w
}

proc ::cndb::tracks::adjust {{action apply} {choice ""}} {
    variable active
    variable mode
    variable lower
    variable upper
    set m $::cndb::panel::molecule
    if {![info exists active($m)] || $::cndb::tools::busy} {return}
    set data $active($m)
    set ramp [dict get $data ramp]
    if {$action eq "auto"} {
        lassign [limits $data $mode] lower upper
    } elseif {$action in {low high}} {
        if {$choice eq "custom"} {
            set choice [tk_chooseColor -parent $::cndb::panel::win -initialcolor [dict get $ramp $action] \
                -title "Choose $action signal color"]
            if {$choice eq "" || $::cndb::panel::molecule != $m || ![info exists active($m)]} {return}
        }
        dict set ramp $action $choice
    }
    if {[catch {
        setRamp $m $mode $lower $upper [dict get $ramp low] [dict get $ramp high]
    } why]} {
        ::cndb::panel::message $why 1
        return
    }
    ::cndb::panel::legend
    plot
    ::cndb::panel::message ""
}

proc ::cndb::tracks::chip {key color} {
    set icon ::cndb::tracks::chip_$key
    if {$icon ni [image names]} {image create photo $icon -width 15 -height 15}
    $icon put #aab2b9 -to 0 0 15 15
    $icon put $color -to 1 1 14 14
    return $icon
}

proc ::cndb::tracks::legend {bar m} {
    variable active
    set ramp [dict get $active($m) ramp]
    set colors [dict get $active($m) colors]
    ttk::label $bar.name -text [dict get $active($m) label] -width 22
    foreach {key title choices} {
        low Low {White #ffffff {Light gray} #f3f4f6 {Pale blue} #eef2f6}
        high High {{NDB green} #00843d Blue #174d9f Purple #64338c Red #ba2031 Teal #006b74 Orange #c25106}
    } {
        set btn $bar.$key
        ttk::menubutton $btn -text $title -image [chip $key [dict get $ramp $key]] \
            -compound left -menu $btn.menu
        set menu [menu $btn.menu -tearoff 0]
        foreach {name hex} $choices {
            $menu add command -label $name -compound left -image [chip [string range $hex 1 end] $hex] \
                -command [list ::cndb::tracks::adjust $key $hex]
        }
        $menu add separator
        $menu add command -label "Custom…" -command [list ::cndb::tracks::adjust $key custom]
    }
    set icon ::cndb::tracks::legendImage
    if {$icon ni [image names]} {image create photo $icon -width 100 -height 15}
    set x 0
    set n [llength $colors]
    foreach c $colors {
        $icon put $c -to [expr {100*$x/$n}] 0 [expr {100*($x+1)/$n}] 15
        incr x
    }
    ttk::label $bar.scale -image $icon
    ttk::button $bar.clear -text "Clear track" -command [list ::cndb::tracks::clear $m]
    pack $bar.name $bar.low $bar.scale $bar.high $bar.clear -side left -padx {0 4}
}

proc ::cndb::tracks::rangeControls {w} {
    ttk::label $w.title -text Scale
    ttk::combobox $w.mode -state readonly -width 7 -values {Rank Signal} -textvariable ::cndb::tracks::mode
    bind $w.mode <<ComboboxSelected>> {::cndb::tracks::adjust auto}
    foreach {key text var} {min Min lower max Max upper} {
        ttk::label $w.l$key -text $text
        ttk::entry $w.$key -width 7 -textvariable ::cndb::tracks::$var -justify right
        bind $w.$key <Return> ::cndb::tracks::adjust
        bind $w.$key <Escape> ::cndb::tracks::syncRamp
    }
    ttk::button $w.apply -text Apply -width 6 -command ::cndb::tracks::adjust
    ttk::button $w.auto -text Auto -width 6 -command {::cndb::tracks::adjust auto}
    grid columnconfigure $w {3 5} -weight 1
    grid $w.title $w.mode $w.lmin $w.min $w.lmax $w.max $w.apply $w.auto -sticky ew -padx 3
}

# The strip shows the strongest rank per column, in CNDB bead order.
proc ::cndb::tracks::plot {} {
    variable active
    variable summary
    set canvas $::cndb::panel::win.body.tracks.strip
    $canvas delete all
    set m $::cndb::panel::molecule
    set summary "Select an ENCODE track or load a local file."
    if {![info exists active($m)]} {grid remove $canvas; return}
    set levels [dict get $active($m) bands]
    set n [llength $levels]
    set mode [dict get $active($m) ramp mode]
    set hint [expr {$mode eq "Rank" ? "NDB rank (0–9)" : "Linear signal"}]
    set summary "[dict get $active($m) chr]  ·  [dict get $active($m) nonzero] / $n positive sites  ·  $hint  ·  Hover for values"
    grid $canvas
    set w [expr {max(1, [winfo width $canvas])}]
    set peak [lrepeat $w 0]
    set ::cndb::tracks::siteAt {}
    set i 0
    foreach level $levels {
        set x [expr {int(double($i)*$w/$n)}]
        set s [lindex [dict get $active($m) signals] $i]
        if {![dict exists $::cndb::tracks::siteAt $x] ||
            $s > [lindex [dict get $::cndb::tracks::siteAt $x] 1]} {
            dict set ::cndb::tracks::siteAt $x [list $i $s]
            lset peak $x $level
        }
        incr i
    }
    set colors [dict get $active($m) colors]
    set top [expr {[llength $colors]-1}]
    set dx [expr {max(1,ceil(double($w)/$n))}]
    set x 0
    foreach level $peak {
        if {$level} {
            $canvas create rectangle $x 31 [expr {$x+$dx}] [expr {31-27.0*$level/$top}] \
                -fill [lindex $colors $level] -outline {}
        }
        incr x
    }
}

proc ::cndb::tracks::hover {canvas x} {
    variable active
    variable siteAt
    variable positions
    variable summary
    set m $::cndb::panel::molecule
    if {![info exists active($m)] || ![info exists siteAt]} {return}
    if {![dict exists $siteAt $x]} {
        set n [llength $positions($m)]
        set w [winfo width $canvas]
        set x [expr {int(floor(double($x)*$n/$w)*$w/$n)}]
        if {![dict exists $siteAt $x]} {return}
    }
    lassign [dict get $siteAt $x] i value
    lassign [lindex $positions($m) $i] start end
    set level [lindex [dict get $active($m) levels] $i]
    set summary [format "%s  %s–%s bp   ·   Site %d   ·   Max %.5g   ·   Rank %d/9" \
        [dict get $active($m) chr] $start $end $i $value $level]
}

proc ::cndb::tracks::build {w} {
    ttk::label $w.context -textvariable ::cndb::tracks::context -font TkHeadingFont -wraplength 530
    ttk::combobox $w.choice -textvariable ::cndb::tracks::selected -state readonly -height 12
    ttk::combobox $w.assay -width 10 -state readonly -textvariable ::cndb::tracks::assay
    bind $w.assay <<ComboboxSelected>> ::cndb::tracks::filterAssay
    ttk::label $w.hint -wraplength 395
    ttk::entry $w.find -width 13
    bind $w.find <FocusIn> {::cndb::panel::message "Search by target, file, experiment, input or related."}
    bind $w.find <KeyRelease> ::cndb::tracks::filterAssay
    bind $w.find <Escape> [list $w.find delete 0 end]
    bind $w.find <Return> [list $w.load invoke]
    ttk::button $w.load -text "Load track" -command ::cndb::tracks::load
    grid columnconfigure $w 0 -weight 1
    grid $w.context $w.assay -sticky w -pady {0 4}
    grid $w.hint $w.find -sticky ew
    grid $w.choice $w.load -sticky ew -padx {0 4}
    set row [ttk::frame $w.local]
    ttk::label $row.title -text "Local track"
    ttk::label $row.c -text "Chromosome"
    ttk::entry $row.chr -width 8 -textvariable ::cndb::tracks::chromosome
    ttk::combobox $row.type -state readonly -width 9 -values {Auto BED Peaks bedGraph} -textvariable ::cndb::tracks::format
    ttk::button $row.browse -text "Open…" -command ::cndb::tracks::browse
    grid columnconfigure $row 0 -weight 1
    grid $row.title $row.c $row.chr $row.type $row.browse -sticky w -padx 4
    grid $row - -sticky ew -pady 5
    rangeControls [ttk::frame $w.range]
    grid $w.range - -sticky ew -pady {0 5}
    ttk::label $w.summary -textvariable ::cndb::tracks::summary
    canvas $w.strip -width 100 -height 32 -highlightthickness 0 -background #f2f4f6
    grid $w.summary - -sticky w
    grid $w.strip - -sticky ew -pady {4 0}
    bind $w.strip <Configure> ::cndb::tracks::plot
    bind $w.strip <Motion> {::cndb::tracks::hover %W %x}
    bind $w.strip <Leave> ::cndb::tracks::plot
}
