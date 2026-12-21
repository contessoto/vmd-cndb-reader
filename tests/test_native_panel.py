"""Opt in on a desktop to exercise VMD's bundled Tk menu and controls."""
import os
import subprocess

import h5py
import numpy as np
import pytest

from test_native_range import launcher


PANEL_TEST = r"""
after 300 {
set resultFile [open panel-result.txt w]
if {[catch {
    menu cndb_quick on
    update
    set b .cndb_stream.body
    if {![winfo ismapped $b]} {error "Panel did not appear"}
    set e $b.encode
    if {![winfo ismapped $e] || [llength [$e.models cget -values]] < 56} {error "Missing models"}
    foreach key {Calu3_GRCh38 enCSR579dut ENCFF577IVZ} {
        $e.query insert 0 $key
        if {[$e.load instate disabled] || ![string match *ENCFF577IVZ* [$e.models get]]} {error "Search $key"}
        $e.query delete 0 end
    }
    foreach key {GRCh38 nonexistent} {
        $e.query insert 0 $key
        if {[$e.load instate !disabled]} {error "Implicit choice for $key"}
        $e.query delete 0 end
    }
    if {![winfo ismapped $b.ndb]} {error "Missing NDB browser"}
    $b.ndb.query insert 0 GM12878-chr21-500
    ::cndb::catalog::filter
    if {[$b.ndb.load instate disabled] || ![string match *Mello* [$b.ndb.models get]]} {
        error "NDB model not found"
    }
    $b.ndb.query delete 0 end
    ::cndb::catalog::filter
    if {[llength [$b.ndb.models cget -values]] < 80} {error "Incomplete NDB fallback"}
    # The molfile interface cannot pick a group. The native reader queues
    # the chooser after returning instead of opening an arbitrary trajectory.
    if {![catch {mol new $env(TEST_INPUT) waitfor all}]} {error "Implicit trajectory selection"}
    display update ui
    update
    if {$::cndb::panel::source ne $env(TEST_INPUT) || [llength [molinfo list]]} {
        error "Missing selector or spurious molecule"
    }
    if {[$b.pair.rep cget -values] ne "replica2 replica10"} {error "Wrong replica list"}
    if {[$b.pair.chr cget -values] ne "chr1 chr21"} {error "Wrong initial chromosomes"}
    $b.pair.chr current 1
    event generate $b.pair.chr <<ComboboxSelected>>
    update
    if {$::cndb::panel::trajectory ne "replica2_chr21"} {error "Wrong group"}
    $b.pair.rep current 1
    event generate $b.pair.rep <<ComboboxSelected>>
    update
    if {[$b.pair.chr cget -values] ne "chr7" ||
        $::cndb::panel::trajectory ne "replica10_chr7"} {error "Invalid replica pair"}
    set original [display get rendermode]
    set autoSmooth [expr {"GLSL" in [display get rendermodes] && $original in {Normal GLSL}}]
    $b.open invoke
    set m $::cndb::panel::molecule
    if {$::cndb::panel::smoothView != $autoSmooth ||
        ($autoSmooth && ([display get rendermode] ne "GLSL" ||
            ![info exists ::cndb::rgb::indexPreview($m)] ||
            [lindex $::cndb::rgb::colors($m) 0] ne [colorinfo rgb [colorinfo num]]))} {
        error "Incorrect initial Smooth view or Index scale"
    }
    if {[dict get [::cndb::stats $m] total] != 7} {error "Wrong molecule"}
    $b.title.tracks invoke
    update
    if {[winfo ismapped $e] || [winfo ismapped $b.ndb] || ![winfo ismapped $b.tracks] || [winfo ismapped $b.pair] ||
        [$b.tracks.local.chr get] ne "chr7"} {error "Incorrect track context"}
    set atoms [atomselect $m all]
    set before [$atoms get {type user user2 beta occupancy}]
    set ::cndb::tracks::format bedGraph
    ::cndb::tracks::load [file join [pwd] signal.bedGraph]
    update
    if {$::cndb::panel::colorMode ne "Track" ||
        [dict get $::cndb::tracks::active($m) levels] ne {5 0 0 0 0 0 9}} {
        error "Unexpected signal $::cndb::panel::status"
    }
    mol modmaterial 0 $m Glossy
    update
    if {$::cndb::panel::surface ne "Glossy" || $::cndb::panel::colorMode ne "Track"} {
        error "Native material broke the track"
    }
    $b.views.vmd invoke
    update
    if {$::cndb::panel::colorMode ne "VMD" || ![$b.views.a instate disabled] ||
        ![winfo ismapped $b.legend.back] || ![mol showrep $m 0] || [llength [graphics $m list]]} {
        error "Could not edit the native representation"
    }
    $b.legend.back invoke
    update
    if {$::cndb::panel::colorMode ne "Track" || [$b.views.a instate disabled] ||
        ![info exists ::cndb::rgb::handles($m)]} {error "Could not resume track"}
    mol modmaterial 0 $m AOChalky
    update
    ::cndb::tracks::hover $b.tracks.strip 0
    if {![string match "*1–10 bp*Rank 5/9" $::cndb::tracks::summary]} {error "Signal tooltip"}
    set range $b.tracks.range
    if {![winfo ismapped $range] || [$range.mode get] ne "Rank" || [$range.max get] != 9} {
        error "Missing NDB range"
    }
    $b.legend.low.menu invoke 1
    $b.legend.high.menu invoke 1
    $range.mode set Signal
    event generate $range.mode <<ComboboxSelected>>
    update
    if {[$range.max get] != 3} {error "Signal auto range"}
    $range.max delete 0 end
    $range.max insert 0 4
    $range.apply invoke
    set chosen [dict get $::cndb::tracks::active($m) ramp]
    if {[dict get $chosen low] ne "#f3f4f6" || [dict get $chosen high] ne "#174d9f" ||
        [dict get $chosen mode] ne "Signal" || [dict get $chosen max] != 4 ||
        [dict get $::cndb::tracks::active($m) bands] ne {16 0 0 0 0 0 23}} {
        error "Unexpected linear colors $chosen"
    }
    $range.min delete 0 end
    $range.min insert 0 9
    $range.apply invoke
    if {[dict get $::cndb::tracks::active($m) ramp] ne $chosen} {error "Invalid range applied"}
    $range.auto invoke
    if {[$range.min get] != 0 || [$range.max get] != 3} {error "Auto did not reset limits"}
    set chosen [dict get $::cndb::tracks::active($m) ramp]
    $b.views.a invoke
    $b.nav.next invoke
    if {$::cndb::panel::visible ne "2 sites shown" ||
        [molinfo $m get numreps] != 1 || ![info exists ::cndb::rgb::handles($m)]} {error "Track lost on missing data"}
    $b.nav.previous invoke
    $b.views.all invoke
    $b.colors.ab invoke
    if {[info exists ::cndb::tracks::active($m)]} {error "Track not hidden"}
    $b.colors.track invoke
    $b.colors.style.menu invoke Beads
    if {[dict get $::cndb::tracks::active($m) ramp] ne $chosen} {error "Lost track colors"}
    if {$::cndb::panel::colorMode ne "Track" || [molinfo $m get numreps] != 1 || ![info exists ::cndb::rgb::handles($m)] ||
        [$atoms get {type user user2 beta occupancy}] ne $before} {error "Track affected atom fields"}
    $atoms delete
    $b.legend.clear invoke
    if {$::cndb::panel::colorMode ne "AB" || [$b.colors.track instate !disabled]} {
        error "Track did not restore previous color"
    }
    $b.colors.reset invoke
    $b.title.source invoke
    update
    if {![winfo ismapped $e] || ![winfo ismapped $b.pair] || [winfo ismapped $b.groups]} {error "Source view lost"}
    if {[catch {::cndb::compartment $m invalid}] == 0} {error "Invalid view accepted"}
    if {[colorinfo scale method] ne "CET_R2" || [colorinfo category Display Background] ne "white" ||
        [display get projection] ne "Orthographic"} {error "Unexpected initial scene"}
    $b.colors.ab invoke
    $b.legend.row0.cA.menu invoke 3
    if {[dict get [::cndb::appearance $m] palette A] ne "orange"} {error "A color not applied"}
    $b.colors.subtypes invoke
    $b.legend.row0.cA1.menu invoke 7
    if {[dict get [::cndb::appearance $m] palette A1] ne "green"} {error "A1 color not applied"}
    $b.colors.style.menu.width invoke [$b.colors.style.menu.width index 1.5]
    $b.colors.style.menu.surface invoke Glossy
    update
    if {[dict get [::cndb::appearance $m] width] != 1.5 ||
        [molinfo $m get {{material 0}}] ne "Glossy"} {error "Style controls failed"}
    $b.colors.reset invoke
    if {[molinfo $m get {{color 0} {material 0}}] ne "Index AOChalky"} {error "Reset failed"}
    $b.colors.style.menu invoke Beads
    axes location off
    display update on
    display update ui
    foreach mode {a b other all} {
        $b.views.$mode invoke
        update
        # The GUI coalesces rapid changes. Give it a redraw cycle before
        # exporting each scene from this single startup script.
        display update ui
        after 220 {set ::drawn 1}
        vwait ::drawn
        render Tachyon panel-$mode.dat
    }
    mol addrep $m
    set custom [expr {[molinfo $m get numreps] - 1}]
    mol modselect $custom $m {index 3}
    set before [::cndb::stats $m]
    foreach {mode count} {all 7 b 3 other 1 a 3} {
        $b.views.$mode invoke
        if {$::cndb::panel::visible ne "$count sites shown"} {
            error "Wrong count for $mode ($::cndb::panel::visible)"
        }
    }
    if {[::cndb::stats $m] ne $before ||
        [lindex [molinfo $m get [list [list selection $custom]]] 0] ne "index 3"} {
        error "Filtering changed a stream or an unrelated representation"
    }
    $b.nav.next invoke
    if {[dict get [::cndb::stats $m] observed] != 6} {error "Missing site is visible"}
    if {$::cndb::panel::view ne "A" || $::cndb::panel::visible ne "2 sites shown"} {
        error "Filter lost or masked site included after seek"
    }
    $b.views.all invoke
    if {$::cndb::panel::visible ne "6 sites shown"} {error "All lost the mask"}
    $b.nav.previous invoke
    if {[dict get [::cndb::stats $m] frame_id] ne "1"} {error "Unexpected frame ID"}
    $b.seek set 2
    after 300 {set ::done 1}
    vwait ::done
    if {[dict get [::cndb::stats $m] frame_id] ne "t_99"} {error "Slider seek failed"}
    $b.nav.play invoke
    $b.nav.play invoke
    if {$::cndb::panel::playing || $::cndb::panel::pending ne ""} {error "Pause failed"}

    # Select the three-frame stream from a single-frame molecule with Movie
    # already open. The first return to Movie must keep the edited range.
    set other [::cndb::open $env(TEST_ROOT)]
    ::cndb::panel::attach $other
    $b.title.movie invoke
    update
    set r $b.output.range
    if {[$r.last get] != 0} {error "Expected single-frame movie"}
    $b.active current 0
    event generate $b.active <<ComboboxSelected>>
    update
    if {$::cndb::panel::molecule != $m ||
        [list [$r.first get] [$r.last get] [$r.stride get]] ne {0 2 1}} {
        error "Movie range did not follow the active molecule"
    }
    foreach {key value} {first 1 last 1 stride 2} {
        $r.$key delete 0 end
        $r.$key insert 0 $value
    }
    $b.title.snapshot invoke
    update
    $b.title.movie invoke
    update
    if {[list [$r.first get] [$r.last get] [$r.stride get]] ne {1 1 2}} {
        error "Movie range changed after switching tabs"
    }
    $b.title.source invoke
    mol delete $other
    $b.release invoke
    if {![$b.views.a instate disabled]} {error "Filter enabled without a stream"}
    if {$m ni [molinfo list] || ![catch {::cndb::stats $m}]} {error "Snapshot failed"}
    set ::cndb::panel::source $env(TEST_ROOT)
    $b.inspect invoke
    update
    if {[winfo ismapped $b.pair] || [winfo ismapped $b.groups]} {error "Unneeded group selector"}
    set next $::cndb::panel::molecule
    if {[dict get [::cndb::stats $next] total] != 4 || $m ni [molinfo list]} {
        error "Previous snapshot lost or wrong root trajectory"
    }
    if {"GLSL" in [display get rendermodes]} {
        set menu $b.colors.style.menu
        set scale [colorinfo scale method]
        set camera [molinfo $next get {rotate_matrix scale_matrix center_matrix}]
        if {!$autoSmooth} {$menu invoke "Smooth view*"}
        if {[display get rendermode] ne "GLSL" || ![info exists ::cndb::rgb::indexPreview($next)] ||
            [llength $::cndb::rgb::colors($next)] != 4 ||
            [lindex $::cndb::rgb::colors($next) 0] ne [colorinfo rgb [colorinfo num]]} {
            error "Missing smooth Index view"
        }
        ::cndb::rgb::paint $next motion
        if {$::cndb::rgb::moving($next) ne {} || [info exists ::cndb::rgb::handles($next)] ||
            ![mol showrep $next 0]} {error "Index playback must use only the native rep"}
        ::cndb::rgb::restoreStill $next
        ::cndb::rgb::exportScene smooth-index.dat
        if {![info exists ::cndb::rgb::handles($next)] || [mol showrep $next 0]} {
            error "Smooth view not restored after export"
        }
        $menu invoke "Smooth view*"
        if {[display get rendermode] ne $original || [colorinfo scale method] ne $scale ||
            [molinfo $next get {rotate_matrix scale_matrix center_matrix}] ne $camera ||
            [info exists ::cndb::rgb::indexPreview($next)] || ![mol showrep $next 0]} {
            error "Smooth view left scene changes"
        }
        ::cndb::panel::attach $next
        if {$::cndb::panel::smoothView || [display get rendermode] ne $original} {
            error "Attaching again ignored manual opt-out"
        }
        $menu invoke "Smooth view*"
        mol modstyle 0 $next VDW 0.8 16
        update
        if {$::cndb::panel::colorMode ne "VMD" || ![mol showrep $next 0] ||
            ![winfo exists $b.legend.back]} {error "Native style did not take over"}
        $b.legend.back invoke
        $b.views.vmd invoke
        update
        if {[molinfo $next get numreps] != 1 || [molinfo $next get {{rep 0}}] ne {{VDW 0.8 16}}} {
            error "Lost native style after switching back"
        }
        mol delete $next
        mol delete $m
        update
        if {$::cndb::panel::smoothView || [display get rendermode] ne $original} {
            error "Deleting the last chromosome left GLSL enabled"
        }
    }
    menu cndb_stream off
    puts $resultFile PANEL_PASS
} why]} {puts $resultFile "PANEL_ERROR $why $::errorInfo"}
close $resultFile
# Allow pending FLTK window notifications to run before quitting VMD.
after 750 quit
}
"""


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_native_vmd_menu_and_paired_selection(tmp_path, launcher):
    path = tmp_path / "groups [literal].cndb"
    root = tmp_path / "single.cndb"
    (tmp_path / "signal.bedGraph").write_text("chr7\t0\t1\t2\nchr7\t68\t70\t3\nchr1\t0\t70\t7\n")
    with h5py.File(path, "w") as hdf:
        for name, n in [("replica2_chr21", 5), ("replica2_chr1", 6), ("replica10_chr7", 7)]:
            spatial = hdf.create_group(f"{name}/spatial_position")
            hdf[name]["genomic_position"] = [[10*i+1, 10*i+10] for i in range(n)]
            hdf[name]["types"] = np.array(["A1", "A2", "A", "B", "B1", "B4", "NA"][:n], dtype="S2")
            coords = np.arange(3*n, dtype="f4").reshape(n, 3)
            spatial["1"] = coords
            spatial["t_99"] = coords + 10
            coords[0] = np.nan
            spatial["5"] = coords
    with h5py.File(root, "w") as hdf:
        hdf["1"] = np.arange(12, dtype="f4").reshape(4, 3)
    script = tmp_path / "panel.tcl"
    script.write_text(PANEL_TEST)
    env = dict(HOME=str(tmp_path), PATH="/usr/bin:/bin:/usr/sbin:/sbin",
               TEST_INPUT=str(path), TEST_ROOT=str(root))
    # Let VMD finish its startup script before testing redraws. Keep stdin
    # open until quit so a non-interactive shell cannot trigger an early exit.
    log = tmp_path / "vmd.log"
    with log.open("w") as out, subprocess.Popen(
        [str(launcher), "-e", str(script)], cwd=tmp_path, env=env,
        stdin=subprocess.PIPE, stdout=out, stderr=subprocess.STDOUT,
    ) as process:
        try:
            code = process.wait(timeout=45)
        except subprocess.TimeoutExpired:
            process.kill()
            raise
    status = tmp_path / "panel-result.txt"
    assert code == 0 and status.exists(), log.read_text()
    assert status.read_text().strip() == "PANEL_PASS", status.read_text()
    for mode, count in {"all": 7, "a": 3, "b": 3, "other": 1}.items():
        scene = (tmp_path / f"panel-{mode}.dat").read_text()
        assert sum(line.lower().startswith("sphere ") for line in scene.splitlines()) == count, mode
