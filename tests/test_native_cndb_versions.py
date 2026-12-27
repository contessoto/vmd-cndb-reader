"""Interoperability checks across the molfile and live playback interfaces."""
from contextlib import nullcontext

import h5py
import numpy as np
import pytest

from test_native_range import embed_index, launcher, range_server, run_vmd


def trajectory(hdf, name, version, indexed):
    hdf.attrs.update(format="cndb", format_version=version)
    group = hdf.require_group(name)
    group["types"] = np.array([1, 2, 3, 4])
    group["genomic_position"] = np.arange(8).reshape(4, 2) + 75000001
    # A preview should never download the whole file.
    hdf["padding"] = np.zeros(1024 * 1024, dtype="u1")
    xyz = np.arange(36, dtype="f8").reshape(3, 4, 3) * 0.125
    labels = [0, 17, 4294967297]
    if version == "3.0":
        group.create_dataset("coordinates", data=xyz, chunks=(2, 2, 3),
                             compression="gzip", shuffle=True)
        group["frame_ids"] = np.array(labels, dtype="<i8")
        group["frame_ids"].attrs["prefix"] = "t_"
        if indexed:
            embed_index(hdf, group)
    else:
        frames = group if name == "/" else group.create_group("spatial_position")
        table = []
        for label, frame in zip(labels, xyz):
            ds = frames.create_dataset(f"t_{label}", data=frame)
            table.append((label, h5py.h5o.get_info(ds.id).addr))
        if indexed:
            group["_cndb_offsets"] = np.array(table, dtype="<u8")
            group["_cndb_offsets"].attrs["prefix"] = np.bytes_("t_")
    return xyz


@pytest.mark.parametrize("remote", [True, False])
@pytest.mark.parametrize("name,version,indexed", [
    ("replica1_chr1", "2.1", True), ("/", "2.1", False),
    ("/", "3.0", False), ("replica1_chr1", "3.0", True)])
def test_versioned_playback(tmp_path, launcher, name, version, indexed, remote):
    path = tmp_path / "v.cndb"
    with h5py.File(path, "w") as hdf:
        expected = trajectory(hdf, name, version, indexed)
    transport = range_server(path) if remote else nullcontext((str(path), []))
    with transport as (source, requests):
        result = run_vmd(launcher, tmp_path, source, """
            puts "AVAILABLE=[::cndb::inspect $env(SOURCE)]"
            set m [::cndb::open $env(SOURCE)]
            set s [::cndb::stats $m]
            puts "FORMAT=[dict get $s format_version]"
            puts "INDEX=[dict get $s indexed]"
            puts "LABELS=[::cndb::frame $m 2] [::cndb::frame $m 0] [::cndb::frame $m 1]"
            set sel [atomselect $m all]
            puts "X=[$sel get x]"
            puts "TYPES=[$sel get type]"
            $sel delete
            ::cndb::close $m
            set other [mol new $env(SOURCE) type cndb first 2 last 2 waitfor all]
            set atoms [atomselect $other all]
            puts "LAST=[$atoms get x]"
            $atoms delete
            mol delete all
        """)
    assert result["AVAILABLE"] == name
    assert result["FORMAT"] == version
    assert int(result["INDEX"]) == indexed
    assert result["LABELS"] == "t_4294967297 t_0 t_17"
    assert result["TYPES"] == "A2 B1 B2 B3"
    np.testing.assert_array_equal(np.fromstring(result["X"], sep=" "), expected[1, :, 0])
    np.testing.assert_array_equal(np.fromstring(result["LAST"], sep=" "), expected[2, :, 0])
    if remote:
        assert 0 < sum(end - start + 1 for start, end, _ in requests) < path.stat().st_size


def test_frame_ids_and_sparse_packed_replicas(launcher, tmp_path):
    path = tmp_path / "mixed.cndb"
    with h5py.File(path, "w") as hdf:
        hdf.require_group("Header").attrs["format_version"] = "3.0"
        for name, ids in [("ok", [0, 10]), ("negative", [-1, 9]), ("descending", [10, 7]),
                          ("duplicate", [5, 5]), ("short", [1])]:
            xyz = np.ones((2, 3, 3), dtype="f4")
            xyz[1, 1] = np.nan
            hdf[f"{name}/coordinates"] = xyz
            hdf[f"{name}/frame_ids"] = np.asarray(ids, dtype="<i8")
    result = run_vmd(launcher, tmp_path, str(path), """
        if {![catch {::cndb::open $env(SOURCE)}]} {error "Implicit group selection"}
        foreach invalid {negative descending duplicate short} {
            if {![catch {::cndb::open $env(SOURCE) -trajectory $invalid}]} {
                error "Malformed $invalid frame_ids accepted"
            }
        }
        set m [::cndb::open $env(SOURCE) -trajectory ok]
        puts "LABEL=[::cndb::frame $m 1]"
        puts "COUNT=[dict get [::cndb::stats $m] observed]"
        ::cndb::close $m
    """)
    assert result["LABEL"] == "10" and result["COUNT"] == "2"


def test_reject_unknown_version(tmp_path, launcher):
    path = tmp_path / "future.cndb"
    with h5py.File(path, "w") as hdf:
        hdf.attrs["format_version"] = "6.0"
        hdf["1"] = np.ones((3, 3))
    result = run_vmd(launcher, tmp_path, str(path), """
        if {![catch {::cndb::open $env(SOURCE)} why]} {error "Accepted future version"}
        puts "WHY=$why"
    """)
    assert "version" in result["WHY"]


def test_stale_compact_table_defers_to_hdf5(tmp_path, launcher):
    path = tmp_path / "appended.cndb"
    with h5py.File(path, "w") as hdf:
        xyz = trajectory(hdf, "/", "2.1", True)
        hdf["_cndb_offsets"].attrs["link_count"] = len(hdf)
        hdf["t_4294967298"] = xyz[0]
    with range_server(path) as (url, _):
        result = run_vmd(launcher, tmp_path, url, """
            set m [::cndb::open $env(SOURCE)]
            puts "LAST=[::cndb::frame $m 3]"
            ::cndb::close $m
        """)
    assert result["LAST"] == "t_4294967298"


def test_public_share_links_do_not_rewrite_other_urls(tmp_path, launcher):
    result = run_vmd(launcher, tmp_path, "", """
        foreach {name link} {
            DROPBOX https://www.dropbox.com/scl/fi/abc/a.cndb?rlkey=key&dl=0
            GOOGLE https://drive.google.com/file/d/ABC-123/view?resourcekey=key_1
            ONEDRIVE https://1drv.ms/u/abc?foo=1
            SIGNED https://storage.example/path?token=abc%3D&z=2
            LOOKALIKE https://www.dropbox.com.example/s/a?dl=0
        } {puts "$name=[::cndb::_source download_url $link]"}
        if {![catch {::cndb::_source download_url https://user:pass@example.org/a}]} {
            error "Embedded credentials accepted"
        }
    """)
    assert result["DROPBOX"] == "https://www.dropbox.com/scl/fi/abc/a.cndb?rlkey=key&dl=1"
    assert result["GOOGLE"] == "https://drive.google.com/uc?export=download&id=ABC-123&resourcekey=key_1"
    assert result["ONEDRIVE"] == "https://1drv.ms/u/abc?foo=1&download=1"
    assert result["SIGNED"] == "https://storage.example/path?token=abc%3D&z=2"
    assert result["LOOKALIKE"] == "https://www.dropbox.com.example/s/a?dl=0"
