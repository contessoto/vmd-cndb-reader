# The downloaded catalog supplies relative IDs only. Keep the origin fixed.
namespace eval ::cndb::catalog {
    variable ndb {}
    variable models {}
    variable rows
    variable initialized 0
}

proc ::cndb::catalog::init {} {
    variable initialized
    if {$initialized} {return}
    variable models
    variable rows
    set ids {}
    foreach line [split $::cndb::tracks::catalog "\n"] {
        lassign [split $line "\t"] kind file dataset url assembly sample
        switch -- $kind {
            M {dict set models "$sample  ·  $assembly  ·  $file  ·  $dataset" [list $url ${sample}_$assembly]}
            N {lappend ids $file; continue}
            "" {continue}
        }
        lappend rows($file) $line
    }
    setNdb $ids
    set initialized 1
}

proc ::cndb::catalog::setNdb {ids} {
    variable ndb
    set next {}
    foreach id [lsort -unique -dictionary $ids] {
        if {![regexp {^[a-zA-Z0-9_-][a-zA-Z0-9_.-]*/[a-zA-Z0-9_-][a-zA-Z0-9_.-]*\.cndb$} $id]} {continue}
        lassign [split $id /] study file
        dict set next "[file rootname $file]  ·  $study" "https://ndb.rice.edu/d/$id"
    }
    if {![dict size $next]} {error "No usable CNDB links in the NDB response."}
    set ndb $next
}

proc ::cndb::catalog::refresh {} {
    variable ndb
    ::cndb::panel::message "Fetching NDB catalog…"
    if {[catch {
        set json [::cndb::_ndbcatalog]
        set ids {}
        foreach {match id} [regexp -all -inline {"id"\s*:\s*"([^"]+\.cndb)"} $json] {
            lappend ids $id
        }
        setNdb $ids
    } why]} {
        ::cndb::panel::message "NDB unavailable. Keeping [dict size $ndb] links. $why" 1
        return
    }
    filter
    ::cndb::panel::message "Updated NDB catalog · [dict size $ndb] files"
}

proc ::cndb::catalog::filter {} {
    variable ndb
    set w $::cndb::panel::win.body.ndb
    set key [string trim [$w.query get]]
    set choices {}
    dict for {label url} $ndb {
        if {$key eq "" || [string first [string tolower $key] [string tolower $label]] >= 0} {
            lappend choices $label
        }
    }
    $w.models configure -values $choices
    set n [llength $choices]
    $w.models set "Choose from $n NDB files"
    if {$n == 1} {$w.models current 0}
    $w.load state [expr {$n == 1 ? "!disabled" : "disabled"}]
}

proc ::cndb::catalog::load {} {
    variable ndb
    set w $::cndb::panel::win.body.ndb
    set key [$w.models get]
    if {![dict exists $ndb $key]} {return}
    set ::cndb::panel::source [dict get $ndb $key]
    ::cndb::panel::inspect 1
}

proc ::cndb::catalog::controls {b} {
    init
    set w [ttk::frame $b.ndb]
    grid $w -columnspan 3 -sticky ew -padx {0 5} -pady {0 5}
    grid columnconfigure $w 2 -weight 1
    ttk::label $w.title -text NDB -font TkHeadingFont -width 8
    ttk::entry $w.query -width 14
    ttk::combobox $w.models -state readonly -width 24 -height 14
    ttk::button $w.load -text Fetch -command ::cndb::catalog::load
    ttk::button $w.refresh -text Refresh -command ::cndb::catalog::refresh
    grid $w.title $w.query $w.models $w.load $w.refresh -sticky ew -padx 2
    bind $w.query <KeyRelease> ::cndb::catalog::filter
    bind $w.query <Return> ::cndb::catalog::load
    bind $w.query <Escape> [list $w.query delete 0 end]
    bind $w.models <<ComboboxSelected>> [list $w.load state !disabled]
    filter
}
