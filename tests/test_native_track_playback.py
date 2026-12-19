"""Exercise VMD's own graphics allocator and validate playback in a fresh process."""
import h5py
import numpy as np

from test_native_range import launcher, run_vmd


def test_playback_reuses_markers_and_restores_color(launcher, tmp_path):
    path = tmp_path / "chr1.cndb"
    n = 2048
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array(["A1", "B2"] * (n // 2), dtype="S2")
        s = np.arange(n, dtype="f4")
        xyz = np.column_stack((np.sin(s), np.cos(s), s * .1))
        hdf["1"] = xyz
        hdf["2"] = xyz + 1
        xyz[2:5] = np.nan
        hdf["3"] = xyz
    result = run_vmd(launcher, tmp_path, str(path), r"""
        set m [::cndb::open $env(SOURCE)]
        set other [::cndb::open $env(SOURCE)]
        set mark [graphics $m sphere {0 2 3}]
        set a [atomselect $m all]
        set fields [$a get {beta occupancy user2 type}]
        set values [lrepeat 1024 0 9]
        set data [dict create levels $values signals $values chr chr1 label A nonzero 1024]
        ::cndb::tracks::overlay $m $data
        ::cndb::tracks::overlay $other $data
        set original $::cndb::rgb::colors($m)
        set untouched [graphics $other list]
        set ::cndb::panel::molecule $m
        set ::cndb::panel::playing 1
        proc rss {} {string trim [exec ps -o rss= -p [pid]]}
        proc countBatch {args} {
            if {[lindex [lindex $args 0] 2] eq "spheretube"} {incr ::batches}
        }
        set batches 0
        trace add execution graphics enter countBatch
        for {set i 0} {$i < 120} {incr i} {
            ::cndb::frame $m [expr {$i % 2}]
            if {$i == 19} {
                set before [rss]
                set ids [graphics $m list]
                set first [lindex $::cndb::rgb::markers($m) 0]
                set xyz [graphics $m info $first]
            }
            if {$i == 20 && $xyz eq [graphics $m info $first]} {error "Marker did not move"}
        }
        puts "DELTA=[expr {[rss]-$before}]"
        if {$ids ne [graphics $m list] || [llength $::cndb::rgb::markers($m)] != 1024 ||
            ![mol showrep $m 0] || [molinfo $m get {numreps numframes}] ne {1 1}} {
            error "Playback accumulated objects"
        }
        ::cndb::frame $m 2
        if {[llength $::cndb::rgb::markers($m)] != 2045} {error "Masked positions drawn"}
        ::cndb::frame $m 0
        ::cndb::compartment $m A
        if {[mol showrep $m 0] || [llength $::cndb::rgb::markers($m)] != 1024} {
            error "Filtered backbone bridged gaps"
        }
        ::cndb::compartment $m All
        if {$batches} {error "Allocated new RGB batches while playing"}
        set ::cndb::panel::playing 0
        ::cndb::rgb::restoreStill $m
        trace remove execution graphics enter countBatch
        if {$batches != 1 || [mol showrep $m 0] || $original ne $::cndb::rgb::colors($m) ||
            [$a get {beta occupancy user2 type}] ne $fields || $untouched ne [graphics $other list]} {
            error "Wrong color or atom fields after playback"
        }
        ::cndb::tracks::clear $m
        if {[graphics $m list] ne $mark} {error "Left markers behind or removed user graphics"}
        $a delete
    """)
    # 100 frames used to retain about 28 MiB on VMD 2.0b1. Allow allocator noise.
    assert int(result["DELTA"]) < 12 * 1024


def test_signal_preview_clipping_and_clear(launcher, tmp_path):
    path = tmp_path / "values.cndb"
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array(["A1", "A1", "B2", "B2", "B2"], dtype="S2")
        hdf["1"] = np.arange(15, dtype="f4").reshape(5, 3)
    run_vmd(launcher, tmp_path, str(path), r"""
        set m [::cndb::open $env(SOURCE)]
        set ::cndb::panel::molecule $m
        set ::cndb::panel::playing 1
        set data [dict create levels {0 1 2 8 9} signals {0 2 5 8 11} chr chr1 label B nonzero 4]
        ::cndb::tracks::overlay $m $data
        ::cndb::tracks::setRamp $m Signal 2 8 #ffffff #174d9f
        set sizes [lmap p $::cndb::rgb::motionStyle($m) {lindex $p 1}]
        lassign $sizes zero low mid high clipped
        if {$zero != 0 || $low != 0 || $mid <= 1 || $mid >= $high || $high != $clipped ||
            abs(($mid*$mid-1)/($high*$high-1) - 0.5) > 1e-6} {error "Wrong mapping $sizes"}
        ::cndb::appearance $m -style Beads
        if {[llength $::cndb::rgb::markers($m)] != 5} {error "Missing beads"}
        ::cndb::tracks::clear $m
        if {[graphics $m list] ne "" || [info exists ::cndb::rgb::moving($m)]} {
            error "Playback graphics not released"
        }
    """)


def test_visible_track_material(launcher, tmp_path):
    """Check the exported primitives, not just the hidden backbone's material."""
    path = tmp_path / "chr1.cndb"
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array(["A1", "A1", "B2"], dtype="S2")
        hdf["1"] = np.array([[0, 0, 0], [1, 0, 0], [2, 1, 0]], dtype="f4")
    run_vmd(launcher, tmp_path, str(path), r"""
        axes location off
        set m [::cndb::open $env(SOURCE)]
        set ::cndb::panel::molecule $m
        ::cndb::tracks::overlay $m [dict create levels {0 4 9} signals {0 4 9} chr chr1 label A nonzero 2]
        proc checkMaterial {expected} {
            display update
            render Tachyon track.dat
            set f [open track.dat r]
            set scene [read $f]
            close $f
            set values [regexp -all -inline {Ambient [^ ]+ Diffuse ([^ ]+)} $scene]
            if {![llength $values]} {error "No visible geometry"}
            foreach {match diffuse} $values {
                if {abs($diffuse - [lindex [material settings $expected] 2]) > 0.0001} {
                    error "Expected $expected, got $match"
                }
            }
        }
        checkMaterial AOChalky
        ::cndb::appearance $m -material Opaque
        checkMaterial Opaque
        ::cndb::appearance $m -material AOChalky
        ::cndb::frame $m 0
        checkMaterial AOChalky
        set ::cndb::panel::playing 1
        ::cndb::frame $m 0
        checkMaterial AOChalky
        set ::cndb::panel::playing 0
        ::cndb::rgb::restoreStill $m
        checkMaterial AOChalky
    """)
