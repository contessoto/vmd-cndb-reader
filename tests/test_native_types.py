"""Compare ordinary molfile loading and single-frame streaming for each encoding."""
import h5py
import numpy as np
import pytest

from test_native_range import launcher, run_vmd


@pytest.mark.parametrize("layout", ["root", "group"])
@pytest.mark.parametrize("encoding", ["integer", "float", "numeric_text", "fixed", "ascii", "utf8"])
def test_type_encodings(tmp_path, launcher, layout, encoding):
    labels = ["A1", "A2", "B1", "B2", "B3", "B4", "NA"]
    sites = {
        "integer": np.arange(7, dtype="i4"),
        "float": np.arange(7, dtype="f8"),
        "numeric_text": np.arange(7).astype("S2"),
        "fixed": np.array(labels, dtype="S2"),
        "ascii": np.array(labels, dtype=h5py.string_dtype("ascii")),
        "utf8": np.array(labels, dtype=h5py.string_dtype("utf-8")),
    }
    path = tmp_path / "sample.cndb"
    xyz = np.arange(21, dtype="f4").reshape(7, 3) / 4
    with h5py.File(path, "w") as hdf:
        group = hdf if layout == "root" else hdf.create_group("replica1_chr2")
        group["types"] = sites[encoding]
        frames = group if layout == "root" else group.create_group("spatial_position")
        frames["10"] = xyz + 1
        frames["2"] = xyz
    result = run_vmd(launcher, tmp_path, str(path), """
        set readers [lsearch -all -inline -index 1 -glob [plugin list] cndb*]
        if {$readers ne [list [list {mol file reader} cndb]]} {error "Unexpected readers $readers"}
        set m [mol new $env(SOURCE) waitfor all]
        set s [atomselect $m all frame 1]
        puts "LOCAL=[$s get type]"
        puts "X=[$s get x]"
        $s delete
        mol delete $m
        set m [::cndb::open $env(SOURCE)]
        if {[::cndb::frame $m 1] ne "10"} {error "Incorrect frame order"}
        set s [atomselect $m all]
        puts "STREAM=[$s get type]"
        puts "SX=[$s get x]"
        $s delete
        ::cndb::close $m
    """)
    assert result["STREAM"].split() == result["LOCAL"].split() == labels
    for key in ("X", "SX"):
        np.testing.assert_array_equal(np.fromstring(result[key], sep=" "), xyz[:, 0] + 1)
