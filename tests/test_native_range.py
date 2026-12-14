"""Exercise the bundled reader in VMD against a deterministic HTTP Range server."""
from contextlib import contextmanager
import gzip
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import subprocess
from threading import Thread

import h5py
import numpy as np
import pytest


KEYS = ["t_1", "5", "t_12", "4294967297"]


def embed_index(hdf, *groups):
    # Match the gzip JSON object-offset convention without requiring a
    # separate OpenMiChroM checkout to run the native suite.
    index = {}
    for g in (hdf, *groups):
        index[g.name] = {k: h5py.h5o.get_info(obj.id).addr for k, obj in g.items()}
    payload = gzip.compress(json.dumps(index).encode())
    dataset = hdf.create_dataset("_index", data=np.array([np.void(payload)]))
    hdf.attrs["_index_offset"] = h5py.h5o.get_info(dataset.id).addr


def make_trajectory(path, trajectory, indexed=True):
    expected = np.arange(4 * 24 * 3, dtype="f4").reshape(4, 24, 3) / 8
    with h5py.File(path, "w") as hdf:
        group = hdf.require_group(trajectory)
        spatial = group if trajectory == "/" else group.create_group("spatial_position")
        group["types"] = np.arange(24) % 7
        for i, key in enumerate(KEYS):
            # Space out chunks so a short read of the first frame cannot also
            # cache the frames used in the failure/recovery test.
            hdf[f"unrelated_{i}"] = np.zeros(512 * 1024, dtype="u1")
            spatial.create_dataset(key, data=expected[i], chunks=(8, 3),
                                   compression="gzip", shuffle=True, fletcher32=True)
            hdf.flush()
        if indexed:
            embed_index(hdf, group, spatial)
    return expected


@contextmanager
def range_server(path, fault=None):
    payload = path.read_bytes()
    requests = []

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            match = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
            if not match:
                self.send_error(416)
                return
            start, end = map(int, match.groups())
            end = min(end, len(payload) - 1)
            if end < start:
                self.send_error(416)
                return
            active = fault
            if fault in ("etag", "unavailable") and not (path.parent / "fault").exists():
                active = None
            requests.append((start, end, active))
            if active == "unavailable":
                self.send_error(503)
                return
            if active == "ignored":
                self.send_response(200)
                body = payload
            else:
                self.send_response(206)
                first = start + 1 if active == "wrong-start" else start
                self.send_header("Content-Range", f"bytes {first}-{end}/{len(payload)}")
                body = payload[start:end + 1]
            self.send_header("ETag", '"changed"' if active == "etag" else '"original"')
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            try:
                self.wfile.write(body)
            except (BrokenPipeError, ConnectionResetError):
                pass  # The client aborts a full-body response immediately.

    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as http:
        thread = Thread(target=http.serve_forever, kwargs={"poll_interval": 0.02}, daemon=True)
        thread.start()
        try:
            yield f"http://127.0.0.1:{http.server_port}/{path.name}", requests
        finally:
            http.shutdown()
            thread.join()


@pytest.fixture
def launcher():
    app = os.environ.get("VMD_CNDB_TEST_APP")
    if not app:
        pytest.skip("Set VMD_CNDB_TEST_APP to an app built with native HTTP support")
    return Path(app).resolve() / "Contents/MacOS/startup.command"


def run_vmd(launcher, directory, url, script, trajectory="/"):
    env = {"HOME": str(directory), "PATH": "/usr/bin:/bin:/usr/sbin:/sbin",
           "SOURCE": url, "TRAJECTORY": trajectory}
    program = "if {[catch {\n" + script + """
        puts TEST_OK
    } reason]} {puts "TEST_ERROR=$reason"}
    quit
    """
    result = subprocess.run([str(launcher), "-dispdev", "text", "-eofexit"], cwd=directory,
                            input=program, text=True, capture_output=True, env=env, timeout=30)
    log = result.stdout + result.stderr
    assert result.returncode == 0 and "TEST_OK" in result.stdout.splitlines(), log
    return dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)


@pytest.mark.parametrize("trajectory,indexed", [("replica1_chr21", True), ("/", True), ("/", False)])
def test_native_range_random_access_and_cache(launcher, tmp_path, trajectory, indexed):
    path = tmp_path / "frames.cndb"
    expected = make_trajectory(path, trajectory, indexed)
    with range_server(path) as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, """
            puts "AVAILABLE=[::cndb::inspect $env(SOURCE)]"
            set m [::cndb::open $env(SOURCE) -trajectory $env(TRAJECTORY)]
            set atoms [atomselect $m all]
            set out [open coords.f32 wb]
            set labels {}
            foreach pos {0 3 1 3} {
                lappend labels [::cndb::frame $m $pos]
                puts -nonewline $out [binary format f* [concat {*}[$atoms get {x y z}]]]
                lappend wire [dict get [::cndb::stats $m] bytes]
            }
            close $out
            puts "LABELS=$labels"
            puts "WIRE=$wire"
            puts "RESIDENT=[molinfo $m get numframes]"
            dict for {k v} [::cndb::stats $m] {puts "STAT_$k=$v"}
            $atoms delete
            ::cndb::close $m
            if {![catch {::cndb::frame $m 0}]} {error "Closed reader accepted a request"}
            mol delete $m
        """, trajectory)
    assert fields["AVAILABLE"] == trajectory
    assert fields["LABELS"].split() == [KEYS[i] for i in (0, 3, 1, 3)]
    np.testing.assert_array_equal(np.fromfile(tmp_path / "coords.f32", dtype="f4"),
                                  expected[[0, 3, 1, 3]].ravel())
    assert fields["RESIDENT"] == "1"
    assert fields["STAT_frame_id"] == KEYS[3]
    assert fields["STAT_position"] == "3" and fields["STAT_frames"] == "4"
    assert fields["STAT_observed"] == fields["STAT_total"] == "24"
    wire = list(map(int, fields["WIRE"].split()))
    assert wire[-1] == wire[-2]  # A return to a cached frame is local.
    assert int(fields["STAT_requests"]) == len(requests)
    assert int(fields["STAT_size"]) == path.stat().st_size
    assert sum(end - start + 1 for start, end, _ in requests) == int(fields["STAT_bytes"])
    assert 0 < wire[-1] < path.stat().st_size // 2
    if indexed:
        with h5py.File(path) as hdf:
            index_offset = hdf["_index"].id.get_offset()
        assert any(start <= index_offset <= end for start, end, _ in requests)


@pytest.mark.parametrize("trajectory", ["/", "chr21"])
def test_native_range_index_before_append(launcher, tmp_path, trajectory):
    path = tmp_path / "appended.cndb"
    expected = make_trajectory(path, trajectory)
    # The writer appended a frame without updating the embedded catalog.
    with h5py.File(path, "r+") as hdf:
        spatial = hdf if trajectory == "/" else hdf[f"{trajectory}/spatial_position"]
        spatial["t_5000000000"] = expected[0] + 8
    with range_server(path) as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            puts "AVAILABLE=[::cndb::inspect $env(SOURCE)]"
            set m [::cndb::open $env(SOURCE)]
            puts "FRAMES=[dict get [::cndb::stats $m] frames]"
            puts "LAST=[::cndb::frame $m 4]"
            ::cndb::close $m
            mol delete $m
        """)
    assert fields["AVAILABLE"] == trajectory
    assert fields["FRAMES"] == "5" and fields["LAST"] == "t_5000000000"


@pytest.mark.parametrize("trajectory", ["1", "t_17"])
def test_native_range_numeric_trajectory_name(launcher, tmp_path, trajectory):
    path = tmp_path / "numeric.cndb"
    make_trajectory(path, trajectory)
    with range_server(path) as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            puts "AVAILABLE=[::cndb::inspect $env(SOURCE)]"
            set m [::cndb::open $env(SOURCE)]
            puts "FRAMES=[dict get [::cndb::stats $m] frames]"
            ::cndb::close $m
            mol delete $m
        """)
    assert fields["AVAILABLE"] == trajectory and fields["FRAMES"] == "4"


@pytest.mark.parametrize("libver", ["earliest", "latest"])
def test_native_range_large_group_index_before_append(launcher, tmp_path, libver):
    path = tmp_path / "large.cndb"
    with h5py.File(path, "w", libver=libver) as hdf:
        group = hdf.create_group("chr21")
        spatial = group.create_group("spatial_position")
        group["types"] = np.arange(24) % 7
        for i in range(40):
            spatial[str(i)] = np.full((24, 3), i, dtype="f4")
        embed_index(hdf, group, spatial)
        spatial["40"] = np.full((24, 3), 40, dtype="f4")
        # Modern dense groups provide a link count. The legacy layout
        # supplies the advertised NDB frame count on the trajectory group.
        if libver == "earliest":
            group.attrs["frame_count"] = 41
    with range_server(path) as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            set m [::cndb::open $env(SOURCE)]
            puts "FRAMES=[dict get [::cndb::stats $m] frames]"
            puts "LAST=[::cndb::frame $m 40]"
            ::cndb::close $m
            mol delete $m
        """)
    assert fields["FRAMES"] == "41" and fields["LAST"] == "40"


def test_native_range_mixed_trajectories_without_index(launcher, tmp_path):
    path = tmp_path / "mixed.cndb"
    expected = make_trajectory(path, "chr21", indexed=False)
    with h5py.File(path, "r+") as hdf:
        hdf["1"] = expected[0]
        hdf["2"] = expected[1]
    with range_server(path) as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            puts "AVAILABLE=[lsort [::cndb::inspect $env(SOURCE)]]"
            if {![catch {::cndb::open $env(SOURCE)}]} {error "Ambiguous open succeeded"}
            foreach name {/ chr21} {
                set m [::cndb::open $env(SOURCE) -trajectory $name]
                puts "FRAMES_$name=[dict get [::cndb::stats $m] frames]"
                ::cndb::close $m
                mol delete $m
            }
        """)
    assert fields["AVAILABLE"].split() == ["/", "chr21"]
    assert fields["FRAMES_/"] == "2" and fields["FRAMES_chr21"] == "4"


@pytest.mark.parametrize("fault", ["ignored", "wrong-start"])
def test_native_range_requires_matching_partial_content(launcher, tmp_path, fault):
    path = tmp_path / "bad.cndb"
    make_trajectory(path, "/")
    with range_server(path, fault) as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, """
            if {![catch {::cndb::inspect $env(SOURCE)} error]} {error "Invalid range accepted"}
            puts "REJECTED=$error"
        """)
    assert requests and "206" in fields["REJECTED"]


@pytest.mark.parametrize("fault", ["etag", "unavailable"])
def test_native_range_retry_preserves_current_frame(launcher, tmp_path, fault):
    path = tmp_path / "retry.cndb"
    make_trajectory(path, "/")
    with range_server(path, fault) as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, """
            set m [::cndb::open $env(SOURCE)]
            set atoms [atomselect $m all]
            set before [$atoms get {x y z user}]
            close [open fault w]
            if {![catch {::cndb::frame $m 1}]} {error "Faulty frame accepted"}
            if {[$atoms get {x y z user}] ne $before} {error "Visible coordinates changed"}
            puts "CURRENT=[dict get [::cndb::stats $m] frame_id]"
            file delete fault
            puts "RETRY=[::cndb::frame $m 1]"
            if {[$atoms get {x y z user}] eq $before} {error "Retry did not advance"}
            $atoms delete
            ::cndb::close $m
            mol delete $m
        """)
    assert any(active == fault for _, _, active in requests)
    assert fields["CURRENT"] == KEYS[0] and fields["RETRY"] == KEYS[1]


def test_reinspect_new_version_while_old_session_stays_open(launcher, tmp_path):
    path = tmp_path / "replacement.cndb"
    make_trajectory(path, "chr21")
    with range_server(path, "etag") as (url, requests):
        fields = run_vmd(launcher, tmp_path, url, """
            set old [::cndb::open $env(SOURCE)]
            close [open fault w]
            if {![catch {::cndb::frame $old 3}]} {error "Accepted a changed ETag"}
            puts "AVAILABLE=[::cndb::inspect $env(SOURCE)]"
            set fresh [::cndb::open $env(SOURCE)]
            puts "FRESH=[::cndb::frame $fresh 3]"
            if {![catch {::cndb::frame $old 3}]} {error "Mixed file versions"}
            puts "OLD=[dict get [::cndb::stats $old] frame_id]"
            foreach m [list $old $fresh] {
                ::cndb::close $m
                mol delete $m
            }
        """)
    assert fields["AVAILABLE"] == "chr21"
    assert fields["OLD"] == KEYS[0] and fields["FRESH"] == KEYS[3]
    assert [active for start, _, active in requests if start == 0] == [None, "etag"]


def test_failed_reinspect_drops_stale_cache(launcher, tmp_path):
    path = tmp_path / "offline.cndb"
    make_trajectory(path, "/")
    with range_server(path, "unavailable") as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            ::cndb::inspect $env(SOURCE)
            close [open fault w]
            if {![catch {::cndb::inspect $env(SOURCE)}]} {error "Stale inspection"}
            if {![catch {::cndb::open $env(SOURCE)}]} {error "Reused stale file"}
            file delete fault
            set m [::cndb::open $env(SOURCE)]
            puts "RETRY=[::cndb::frame $m 3]"
            ::cndb::close $m
            mol delete $m
        """)
    assert fields["RETRY"] == KEYS[3]


@pytest.mark.parametrize("trajectory", ["/", "chr21"])
def test_duplicate_index_key_falls_back_to_hdf5(launcher, tmp_path, trajectory):
    path = tmp_path / "duplicate.cndb"
    make_trajectory(path, trajectory)
    with h5py.File(path, "r+") as hdf:
        # Preserve the count and valid JSON syntax but hide frame 5.
        raw = gzip.decompress(hdf["_index"][0].tobytes())
        assert raw.count(b'"5":') == 1
        bad = gzip.compress(raw.replace(b'"5":', b'"t_1":'))
        del hdf["_index"]
        index = hdf.create_dataset("_index", data=np.array([np.void(bad)]))
        hdf.attrs["_index_offset"] = h5py.h5o.get_info(index.id).addr
    with range_server(path) as (url, _):
        fields = run_vmd(launcher, tmp_path, url, """
            set m [::cndb::open $env(SOURCE)]
            foreach pos {0 1 2 3} {lappend labels [::cndb::frame $m $pos]}
            puts "LABELS=$labels"
            ::cndb::close $m
            mol delete $m
        """)
    assert fields["LABELS"].split() == KEYS


def test_decimal_frame_positions_and_bounds(launcher, tmp_path):
    path = tmp_path / "decimal.cndb"
    with h5py.File(path, "w") as hdf:
        for i in range(12):
            hdf[str(i)] = np.full((4, 3), i, dtype="f4")
    fields = run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        puts "EIGHT=[::cndb::frame $m 08]"
        puts "TEN=[::cndb::frame $m 010]"
        set before [::cndb::stats $m]
        foreach invalid {{} -1 -4294967295 12 0x01 2.5 2147483648 18446744073709551616} {
            if {![catch {::cndb::frame $m $invalid}]} {error "Accepted '$invalid'"}
            if {[::cndb::stats $m] ne $before} {error "Invalid seek changed the current frame"}
        }
        puts "POSITION=[dict get $before position]"
        ::cndb::close $m
        mol delete $m
    """)
    assert fields["EIGHT"] == "8" and fields["TEN"] == fields["POSITION"] == "10"
