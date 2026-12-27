"""Independent wire-format vectors for the molfile and playback entry points."""
from base64 import b64encode
from contextlib import nullcontext
import json
import struct
import zlib

import h5py
import numpy as np
import pytest

from test_native_range import launcher, range_server, run_vmd


def page(obj):
    return zlib.compress(json.dumps(obj, separators=(",", ":")).encode())


def native(path, dtype, paged=False, fault=""):
    raw = bytearray(32768)

    def store(data):
        span = [len(raw), len(data)]
        raw.extend(data)
        return span

    def dataset(arr):
        return {"attrs": {}, "data": [arr.dtype.str, list(arr.shape), b64encode(arr).decode()]}

    count = 80
    xyz = np.arange(count * 12, dtype=dtype).reshape(count, 4, 3)
    intervals = np.arange(8).reshape(4, 2) + 100000001
    annotations = {"attrs": {}, "children": {
        "types": dataset(np.array([1, 2, 3, 4], dtype=">i4")),
        "genomic_position": dataset(intervals.astype(">u8")),
    }}
    keys = [9007199254740993 + i*i for i in range(count)]
    desc = dict(first=keys[0], step=0, count=count, prefix="t_", beads=4, dtype=dtype,
                ids=store(zlib.compress(np.array(keys, dtype="<i8").tobytes())),
                metadata=store(page(annotations)), offset=len(raw))
    widths = []
    frames = []
    for row, frame in enumerate(xyz):
        packed = frame.tobytes()
        if row < count//2:
            # Independently implement the on-disk word predictor using
            # integers, so this test does not import the OpenMiChroM codec.
            w = frame.itemsize
            mask = 2**(w * 8) - 1
            prev = [0]*3
            words = []
            for j, value in enumerate(frame.view(dtype.replace("f", "u")).flat):
                delta = (int(value) - prev[j%3]) & mask
                prev[j%3] = int(value)
                code = ((delta << 1) & mask) ^ (mask if delta >> (8*w-1) else 0)
                words.append(code.to_bytes(w, "little"))
            planes = [bytes(plane) for plane in zip(*words)]
            candidate = b"".join(planes[:-2]) + zlib.compress(b"".join(planes[-2:]))
            if len(candidate) < len(packed):
                packed = candidate
        checksum = zlib.crc32(struct.pack("<II", row, 0) + packed)
        block = struct.pack("<II", len(packed), checksum) + packed
        frames.append(block)

    for start, end in [(0, count//2), (count//2, count)]:
        size = max(map(len, frames[start:end]))
        widths.append([end, [size]])
        for block in frames[start:end]:
            raw.extend(block.ljust(size, b"\0"))
    desc["segments"] = widths
    if fault == "crc":
        raw[desc["offset"] + 8] ^= 1
    if fault == "segments":
        widths[-1][0] -= 1
    if fault == "slot":
        widths[0][1][0] = 8
    if fault == "overflow":
        desc["offset"] = 2**63
    if fault == "step":
        desc["step"] = True
    directory = {"metadata": store(page({"attrs": {}, "children": {}}))}
    if paged:
        directory.update(trajectories={}, pages=[])
        for i in range(2):
            name = f"replica{i+1}_chr21"
            directory["trajectories"][name] = i
            data = page({name: desc})
            directory["pages"].append([*store(data), zlib.crc32(data)])
        if fault == "page":
            directory["pages"][1][2] ^= 1
    else:
        directory["trajectories"] = {"/": desc}
    data = page(directory)
    if fault == "duplicate":
        data = zlib.compress(zlib.decompress(data).replace(b'"step":0', b'"step":2,"step":0'))
    if fault == "trailing":
        data += zlib.compress(b"{}")
    struct.pack_into("<8sQII", raw, 0, b"CNDB5\r\n\x1a", len(raw), len(data), zlib.crc32(data))
    raw[24:24+len(data)] = data
    if fault == "header":
        raw[20] ^= 1
    path.write_bytes(raw)
    return xyz, keys, desc, directory


@pytest.mark.parametrize("dtype", ["<f4", "<f8", ">f4", ">f8"])
@pytest.mark.parametrize("paged", [False, True])
def test_native_direct_seeks(tmp_path, launcher, dtype, paged):
    path = tmp_path / "native.cndb"
    xyz, ids, desc, directory = native(path, dtype, paged)
    with range_server(path) as (source, requests):
        result = run_vmd(launcher, tmp_path, source, """
            set names [::cndb::inspect $env(SOURCE)]
            puts "NAMES=$names"
            set m [::cndb::open $env(SOURCE) -trajectory [lindex $names end]]
            set s [::cndb::stats $m]
            puts "FORMAT=[dict get $s format_version]"
            puts "INDEX=[dict get $s indexed]"
            set a [atomselect $m all]
            puts "TYPES=[$a get type]"
            foreach row {79 4} {
                puts "KEY$row=[::cndb::frame $m $row]"
                puts "X$row=[$a get x]"
            }
            $a delete
            ::cndb::close $m
        """)
    assert result["NAMES"] == ("replica1_chr21 replica2_chr21" if paged else "/")
    assert result["FORMAT"] == "5.0" and result["INDEX"] == "1"
    assert result["TYPES"] == "A2 B1 B2 B3"
    for row in [79, 4]:
        assert result[f"KEY{row}"] == f"t_{ids[row]}"
        np.testing.assert_equal(np.fromstring(result[f"X{row}"], sep=" "), xyz[row, :, 0])
    offsets = [(a, b+1-a) for a, b, _ in requests]
    assert offsets[0] == (0, 32768)
    if paged:
        assert tuple(directory["pages"][1][:2]) in offsets
        assert tuple(directory["pages"][0][:2]) not in offsets
    assert len(offsets) == 6 + int(paged)


def test_native_molfile(tmp_path, launcher):
    path = tmp_path / "local.cndb"
    xyz, *_ = native(path, ">f8")
    for ctx in [nullcontext((str(path), [])), range_server(path)]:
        with ctx as (source, requests):
            result = run_vmd(launcher, tmp_path, source, """
                set m [mol new $env(SOURCE) type cndb first 79 last 79 waitfor all]
                set a [atomselect $m all]
                puts "LAST=[$a get x]"
                $a delete
                mol delete $m
            """)
        np.testing.assert_equal(np.fromstring(result["LAST"], sep=" "), xyz[-1, :, 0])
        if requests:
            assert sum(end-start+1 for start, end, _ in requests) < path.stat().st_size


@pytest.mark.parametrize("fault", ["crc", "segments", "slot", "overflow", "step", "page",
                                    "duplicate", "trailing", "header"])
def test_reject_corrupt_native(launcher, tmp_path, fault):
    path = tmp_path / "bad.cndb"
    native(path, "<f4", fault == "page", fault)
    run_vmd(launcher, tmp_path, str(path), """
        set rejected [catch {
            set names [::cndb::inspect $env(SOURCE)]
            set m [::cndb::open $env(SOURCE) -trajectory [lindex $names end]]
            ::cndb::frame $m 0
        } reason]
        if {!$rejected} {error "Damaged file accepted"}
    """)


@pytest.mark.parametrize("version", ["4.0", "4.1"])
def test_hdf5_user_block(tmp_path, launcher, version):
    path = tmp_path / "hybrid.cndb"
    values = np.arange(48, dtype="<f4").reshape(4, 4, 3)
    hybrid = version == "4.1"
    with h5py.File(path, "w", userblock_size=16384) as hdf:
        hdf.attrs.update(format="cndb", format_version=version)
        hdf["types"] = [b"A1", b"A2", b"B2", b"B3"]
        hdf["frame_ids"] = np.array([10, 20, 30, 40], "<i8")
        options = dict(chunks=(1, 4, 3), compression="gzip", shuffle=True) if hybrid else {}
        cube = hdf.create_dataset("coordinates", data=values, **options)
        hdf.flush()
        if hybrid:
            chunks = [cube.id.get_chunk_info_by_coord((i, 0, 0)) for i in range(4)]
            loc = np.array([chunk.byte_offset for chunk in chunks], "<u8")
            with path.open("rb") as f:
                f.seek(int(loc[0]))
                first = cube.id.read_direct_chunk((0, 0, 0))[1]
                if f.read(len(first)) != first:
                    loc += 16384
            sizes = np.array([chunk.size for chunk in chunks], "<u4")
            loc[1:] -= loc[:-1] + sizes[:-1]
            compressed = zlib.compress(b"".join(x.view("u1").reshape(4, -1).T.tobytes()
                                                 for x in (loc, sizes)))
            table = hdf.create_dataset("_cndb_chunks", data=np.frombuffer(compressed, "u1"))
            record = dict(first=10, step=10, count=4, beads=4, prefix="", dtype="<f4",
                          index=[table.id.get_offset(), len(compressed)])
            directory = page({"trajectories": {"/": record}})
        else:
            directory = page({"/": [10, 10, 4, "", 4, "<f4", cube.id.get_offset()]})
    with path.open("r+b") as f:
        f.seek(16384)
        crc = zlib.crc32(f.read(16384), zlib.crc32(directory))
        f.seek(0)
        f.write(struct.pack("<8sQII", b"CNDB41\r\n" if hybrid else b"CNDB4S\r\n",
                            path.stat().st_size, len(directory), crc) + directory)
    with range_server(path) as (url, _):
        result = run_vmd(launcher, tmp_path, url, """
            set m [::cndb::open $env(SOURCE)]
            set s [::cndb::stats $m]
            puts "FORMAT=[dict get $s format_version]"
            puts "INDEX=[dict get $s indexed]"
            puts "LABEL=[::cndb::frame $m 3]"
            set a [atomselect $m all]
            puts "X=[$a get x]"
            $a delete
            ::cndb::close $m
        """)
    assert result["FORMAT"] == version and result["INDEX"] == "1" and result["LABEL"] == "40"
    np.testing.assert_equal(np.fromstring(result["X"], sep=" "), values[3, :, 0])
    with path.open("r+b") as f:
        f.seek(20)
        f.write(struct.pack("<I", crc ^ 1))
    run_vmd(launcher, tmp_path, str(path), """
        if {![catch {::cndb::inspect $env(SOURCE)}]} {error "Corrupt directory was accepted"}
    """)
