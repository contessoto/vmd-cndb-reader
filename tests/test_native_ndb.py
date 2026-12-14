"""Verify fixed-width NDB and ambiguous CNDB files through VMD itself."""
import h5py
import numpy as np

from test_native_range import launcher, run_vmd


def reporter_row(i, label, x, y, z):
    # OpenMiChroM CustomReporter: the type can expand, adjacent numbers touch.
    return (
        f"CHROM  {i:8d} {label:>2}      A{1:4d} {i:8d}{x:8.3f}{y:8.3f}{z:8.3f}"
        f"{(i-1)*50000+1:10d}{i*50000:10d}    0.000\n"
    )


def test_reporter_preserves_packed_coordinates_and_labels(tmp_path, launcher):
    path = tmp_path / "reporter.ndb"
    labels = ["UNK", "A1", "B", "ABCDEFGHIJKLMNO"]
    xyz = np.array([[1000.125, 7, 4.25], [1000.125, 7, 4.25],
                    [-100.125, 1111.25, -222.375], [1234.125, 2345.25, 3456.5]])
    path.write_text("".join(reporter_row(i, label, *row)
                            for i, (label, row) in enumerate(zip(labels, xyz), 1)))
    result = run_vmd(launcher, tmp_path, str(path), """
        foreach mode {molfile stream} {
            if {$mode eq "molfile"} {
                set m [mol new $env(SOURCE) waitfor all]
            } else {
                set m [::cndb::open $env(SOURCE)]
            }
            set sel [atomselect $m all]
            puts "TYPES_$mode=[$sel get type]"
            puts "RESIDS_$mode=[$sel get resid]"
            puts "XYZ_$mode=[concat {*}[$sel get {x y z}]]"
            puts "STARTS_$mode=[$sel get beta]"
            puts "ENDS_$mode=[$sel get occupancy]"
            $sel delete
            if {$mode eq "stream"} {::cndb::close $m}
            mol delete $m
        }
    """)
    for mode in ("molfile", "stream"):
        assert result[f"TYPES_{mode}"].split() == labels
        assert result[f"RESIDS_{mode}"] == "1 2 3 4"
        np.testing.assert_array_equal(np.fromstring(result[f"XYZ_{mode}"], sep=" "), xyz.ravel())
        np.testing.assert_array_equal(np.fromstring(result[f"STARTS_{mode}"], sep=" "),
                                      [1, 50001, 100001, 150001])
        np.testing.assert_array_equal(np.fromstring(result[f"ENDS_{mode}"], sep=" "),
                                      [50000, 100000, 150000, 200000])


def test_reject_ambiguous_reporter_overflow(tmp_path, launcher):
    path = tmp_path / "overflow.ndb"
    path.write_text(reporter_row(1, "UNK", 10000.125, 7, 4.25))
    run_vmd(launcher, tmp_path, str(path), """
        if {![catch {mol new $env(SOURCE) type cndb waitfor all}]} {
            error "molfile silently accepted an overflowing coordinate"
        }
        if {![catch {::cndb::open $env(SOURCE)}]} {
            error "stream silently accepted an overflowing coordinate"
        }
    """)


def test_mixed_root_and_group_require_explicit_choice(tmp_path, launcher):
    path = tmp_path / "mixed.cndb"
    with h5py.File(path, "w") as hdf:
        hdf["1"] = np.arange(6).reshape(2, 3)
        hdf["chr1/spatial_position/2"] = np.arange(6).reshape(2, 3) + 10
    result = run_vmd(launcher, tmp_path, str(path), """
        if {![catch {mol new $env(SOURCE) type cndb waitfor all}]} {
            error "molfile silently selected a trajectory"
        }
        if {![catch {::cndb::open $env(SOURCE)}]} {
            error "stream silently selected a trajectory"
        }
        foreach name {/ chr1} {
            set env(VMDCNDB_TRAJECTORY) $name
            set m [mol new $env(SOURCE) type cndb waitfor all]
            set sel [atomselect $m all]
            puts "X_$name=[$sel get x]"
            $sel delete
            mol delete $m
        }
    """)
    np.testing.assert_array_equal(np.fromstring(result["X_/"], sep=" "), [0, 3])
    np.testing.assert_array_equal(np.fromstring(result["X_chr1"], sep=" "), [10, 13])
