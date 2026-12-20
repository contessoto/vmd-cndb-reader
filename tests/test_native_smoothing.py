"""Check temporal averaging against VMD's own exported geometry and raw CNDB data."""
import h5py
import numpy as np
import pytest

from test_native_range import launcher, make_trajectory, range_server, run_vmd


def test_stream_smoothing_over_http(tmp_path, launcher):
    path = tmp_path / "remote.cndb"
    xyz = make_trajectory(path, "/", True)
    with range_server(path) as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, r"""
            set m [::cndb::open $env(SOURCE)]
            ::cndb::smooth $m 2
            set sel [atomselect $m all]
            set f [open result.bin wb]
            foreach i {0 1 3 2 0} {
                ::cndb::frame $m $i
                puts -nonewline $f [binary format f* [concat {*}[$sel get {x y z}]]]
            }
            close $f
            puts "FRAMES=[molinfo $m get numframes]"
            ::cndb::smooth $m 0
            puts "RAW=[lindex [$sel get x] 0]"
            $sel delete
            ::cndb::close $m
        """)
    assert requests and fields["FRAMES"] == "1" and float(fields["RAW"]) == xyz[0, 0, 0]
    actual = np.fromfile(tmp_path / "result.bin", "f4").reshape(5, 24, 3)
    expected = [xyz[np.clip(i + np.arange(-2, 3), 0, 3)].mean(axis=0) for i in [0, 1, 3, 2, 0]]
    np.testing.assert_allclose(actual, expected, atol=2e-6)


def test_smoothing_mask_and_transaction(tmp_path, launcher):
    path = tmp_path / "gaps.cndb"
    with h5py.File(path, "w") as f:
        xyz = np.arange(12, dtype="f4").reshape(4, 3)
        for i in range(5):
            row = xyz + i * i
            if i == 1:
                row[1] = np.nan
            if i == 4:
                row[0, 0] = np.nan
            f[str(i + 1)] = row
    result = run_vmd(launcher, tmp_path, str(path), r"""
        set m [::cndb::open $env(SOURCE)]
        ::cndb::smooth $m 1
        ::cndb::frame $m 1
        set a [atomselect $m all]
        puts "MASK=[$a get user]"
        puts "BONDS=[$a getbonds]"
        ::cndb::frame $m 2
        puts "AVERAGE=[$a get x]"
        set before [$a get {x y z user}]
        foreach r {2 -1 101 nope} {
            if {![catch {::cndb::smooth $m $r}]} {error "bad radius $r accepted"}
        }
        if {![catch {::cndb::frame $m 3}] || [::cndb::smooth $m] != 1 ||
            [dict get [::cndb::stats $m] position] != 2 || [$a get {x y z user}] ne $before} {
            error "partial read modified displayed frame"
        }
        ::cndb::smooth $m 0
        puts "RAW=[$a get x]"
        $a delete
    """)
    assert result["BONDS"] == "{} {} 3 2"
    np.testing.assert_array_equal(np.fromstring(result["MASK"], sep=" "), [1, 0, 1, 1])
    np.testing.assert_allclose(np.fromstring(result["AVERAGE"], sep=" "), [14/3, 9.5, 6+14/3, 9+14/3])
    np.testing.assert_array_equal(np.fromstring(result["RAW"], sep=" "), [4, 7, 10, 13])


def test_resident_rgb_matches_native_smoothrep(tmp_path, launcher):
    path = tmp_path / "resident.cndb"
    with h5py.File(path, "w") as f:
        for i, x in enumerate([0, 3, 12, 18, 40]):
            f[str(i + 1)] = np.arange(12, dtype="f4").reshape(4, 3) + x
    result = run_vmd(launcher, tmp_path, str(path), r"""
        set m [mol new $env(SOURCE) type cndb waitfor all]
        display update ui
        ::cndb::appearance $m -style Beads
        mol addrep $m
        set custom [expr {[molinfo $m get numreps]-1}]
        mol smoothrep $m $custom 1
        axes location off
        molinfo $m set {center_matrix scale_matrix} [list [transidentity] [transidentity]]
        set sel [atomselect $m {index 0 2}]
        set values {}
        foreach r {1 2 6} {
            ::cndb::smooth $m $r
            foreach i {0 1 2 3 4} {
                molinfo $m set frame $i
                display update
                set raw [$sel get x]
                set xyz [::cndb::displayXYZ $m $sel]
                if {[$sel get x] ne $raw || [$sel frame] ne "now"} {error "mutated input"}
                lappend values [lindex $xyz 0 0] [lindex $xyz 1 0]
                render Tachyon native-$r-$i.dat
            }
        }
        if {[mol smoothrep $m $custom] != 1} {error "modified user representation"}
        puts "VALUES=$values"
        $sel delete
    """)
    expected = []
    for r in (1, 2, 6):
        for i in range(5):
            lines = (tmp_path / f"native-{r}-{i}.dat").read_text().split("Sphere ")[1:]
            expected.extend(float(lines[j].split()[1]) for j in [0, 2])
    np.testing.assert_allclose(np.fromstring(result["VALUES"], sep=" "), expected, atol=6e-5)
