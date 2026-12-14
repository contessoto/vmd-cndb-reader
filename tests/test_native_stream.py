"""Check the bundled trajectory panel's Tcl API inside a clean VMD process."""

import h5py
import numpy as np
import pytest

from test_native_range import launcher, make_trajectory, range_server, run_vmd


@pytest.mark.parametrize("group,indexed", [("/", False), ("/", True), ("replica2_chr7", True)])
def test_mol_new_url_reads_only_selected_frame(tmp_path, launcher, group, indexed):
    path = tmp_path / "selected.cndb"
    expected = make_trajectory(path, group, indexed)
    with range_server(path) as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, """
            set m [mol new $env(SOURCE) type cndb first 2 last 2 waitfor all]
            set atoms [atomselect $m all]
            puts "READER=[molinfo $m get filetype]"
            puts "FRAMES=[molinfo $m get numframes]"
            set out [open selected.f32 wb]
            puts -nonewline $out [binary format f* [concat {*}[$atoms get {x y z}]]]
            close $out
            $atoms delete
            mol delete $m
        """)
    assert fields["READER"] == "cndb" and fields["FRAMES"] == "1"
    np.testing.assert_array_equal(np.fromfile(tmp_path / "selected.f32", dtype="f4"),
                                  expected[2].ravel())
    assert 0 < sum(end - start + 1 for start, end, _ in requests) < path.stat().st_size // 2


def test_native_stream_rebuilds_mask_and_backbone(tmp_path, launcher):
    path = tmp_path / "changing sites.cndb"
    frames = np.arange(30, dtype="f4").reshape(2, 5, 3) / 4
    frames[0, 2] = np.nan
    frames[1, [0, 4]] = np.nan
    with h5py.File(path, "w") as hdf:
        hdf["1"], hdf["t_100"] = frames
    result = run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        set atoms [atomselect $m all]
        set output [open visible.f32 wb]
        foreach pos {0 1 0} {
            set key [::cndb::frame $m $pos]
            set visible [atomselect $m {user > 0.5}]
            lappend counts [dict get [::cndb::stats $m] observed]
            puts "LOCI_$key=[$visible get resid]"
            puts "BONDS_$key=[join [lmap ids [$atoms getbonds] {join $ids ,}] |]"
            puts -nonewline $output [binary format f* [concat {*}[$visible get {x y z}]]]
            $visible delete
        }
        close $output
        puts "COUNTS=$counts"
        puts "RESIDENT=[molinfo $m get numframes]"
        $atoms delete
        mol delete $m
        display update ui
        if {![catch {::cndb::stats $m}]} {error "Deleted molecule retained an open reader"}
    """)
    assert result["COUNTS"] == "4 3 4"
    assert result["LOCI_1"] == "1 2 4 5"
    assert result["LOCI_t_100"] == "2 3 4"
    assert result["BONDS_1"] == "1|0||4|3"
    assert result["BONDS_t_100"] == "|2|1,3|2|"
    assert result["RESIDENT"] == "1"
    expected = frames[[0, 1, 0]].ravel()
    np.testing.assert_array_equal(np.fromfile(tmp_path / "visible.f32", dtype="f4"),
                                  expected[np.isfinite(expected)])


def test_all_missing_first_frame_recovers_and_hides_sites_on_return(tmp_path, launcher):
    path = tmp_path / "empty first frame.cndb"
    with h5py.File(path, "w") as hdf:
        hdf["0"] = np.full((3, 3), np.nan, dtype="f4")
        hdf["1"] = np.arange(9, dtype="f4").reshape(3, 3)
    result = run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        set sel [atomselect $m all]
        foreach pos {0 1 0} {
            if {$pos != [dict get [::cndb::stats $m] position]} {::cndb::frame $m $pos}
            set visible [atomselect $m {user > 0.5}]
            lappend counts [$visible num]
            lappend observed [dict get [::cndb::stats $m] observed]
            if {!$pos && [$sel getbonds] ne "{} {} {}"} {error "Hidden sites retained bonds"}
            if {$pos} {puts "MEASURED=[$visible get x]"}
            $visible delete
        }
        puts "VISIBLE=$counts"
        puts "OBSERVED=$observed"
        $sel delete
        ::cndb::close $m
    """)
    assert result["VISIBLE"] == result["OBSERVED"] == "0 3 0"
    np.testing.assert_array_equal(np.fromstring(result["MEASURED"], sep=" "), [0, 3, 6])


@pytest.mark.parametrize("invalid", [np.nan, np.inf], ids=["partial_nan", "infinity"])
def test_invalid_frame_preserves_view_and_next_seek_works(tmp_path, launcher, invalid):
    path = tmp_path / "frames.cndb"
    good = np.arange(12, dtype="f4").reshape(4, 3)
    bad = good.copy()
    bad[-1, 2] = invalid
    with h5py.File(path, "w") as hdf:
        hdf["1"] = good
        hdf["5"] = bad
        hdf["22"] = good + 25
    result = run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        set sel [atomselect $m all]
        set before [list [$sel get {x y z user}] [$sel getbonds] [::cndb::stats $m]]
        if {![catch {::cndb::frame $m 1}]} {error "Accepted invalid site data"}
        if {$before ne [list [$sel get {x y z user}] [$sel getbonds] [::cndb::stats $m]]} {
            error "A rejected frame changed the current view"
        }
        puts "RECOVERED=[::cndb::frame $m 2]"
        puts "X=[$sel get x]"
        $sel delete
        ::cndb::close $m
    """)
    assert result["RECOVERED"] == "22"
    np.testing.assert_array_equal(np.fromstring(result["X"], sep=" "), good[:, 0] + 25)


def test_replica_selection_and_independent_sessions(tmp_path, launcher):
    path = tmp_path / "two replicas.cndb"
    with h5py.File(path, "w") as hdf:
        for name, offset in [("replica10_chr21", 100), ("replica2_chr22", 200)]:
            spatial = hdf.create_group(name + "/spatial_position")
            spatial["1"] = np.arange(9).reshape(3, 3) + offset
            spatial["10"] = spatial["1"][:] + 10
    result = run_vmd(launcher, tmp_path, str(path), """
        puts "NAMES=[::cndb::inspect $env(SOURCE)]"
        if {![catch {::cndb::open $env(SOURCE)}]} {error "Implicit replica selection"}
        if {![catch {::cndb::open $env(SOURCE) -trajectory replica2_chr21}]} {
            error "Nonexistent replica/chromosome combination accepted"
        }
        set a [::cndb::open $env(SOURCE) -trajectory replica10_chr21]
        set b [::cndb::open $env(SOURCE) -trajectory replica2_chr22]
        set sa [atomselect $a all]
        puts "FIRST=[$sa get x]"
        $sa delete
        mol delete $a
        display update ui
        ::cndb::frame $b 1
        set sb [atomselect $b all]
        puts "SECOND=[$sb get x]"
        $sb delete
        ::cndb::close $b
        if {$b ni [molinfo list]} {error "Closing a stream deleted the snapshot"}
    """)
    assert result["NAMES"].split() == ["replica2_chr22", "replica10_chr21"]
    np.testing.assert_array_equal(np.fromstring(result["FIRST"], sep=" "), [100, 103, 106])
    np.testing.assert_array_equal(np.fromstring(result["SECOND"], sep=" "), [210, 213, 216])


def test_ndb_stream_uses_source_model_ids_and_chain_boundaries(tmp_path, launcher):
    path = tmp_path / "two chains.ndb"
    path.write_text("".join(
        f"MODEL {key}\n"
        f"CHROM 1 A1 A 1 1 {x} 0 0 1 50000 0.0\n"
        f"CHROM 2 B1 A 2 2 {x+1} 0 0 50001 100000 0.0\n"
        f"CHROM 3 B1 A 2 3 {x+2} 0 0 100001 150000 0.0\nENDMDL\n"
        for key, x in [(2, 0), (47, 10)]
    ))
    result = run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE) -trajectory /]
        set sel [atomselect $m all]
        puts "MODEL=[::cndb::frame $m 1]"
        puts "X=[$sel get x]"
        puts "BONDS=[$sel getbonds]"
        puts "STARTS=[$sel get beta]"
        $sel delete
        ::cndb::close $m
    """)
    assert result["MODEL"] == "47"
    assert result["BONDS"] == "{} 2 1"
    np.testing.assert_array_equal(np.fromstring(result["X"], sep=" "), [10, 11, 12])
    np.testing.assert_array_equal(np.fromstring(result["STARTS"], sep=" "), [1, 50001, 100001])
