"""Fit each frame before smoothing, in VMD and in the single-timestep reader."""
import h5py
import numpy as np
import pytest

from test_native_range import launcher, range_server, run_vmd


def rotating(path, gaps=False):
    xyz = np.array([[0,0,0], [1,0,0], [0,2,0], [0,0,3], [2,2,2]], dtype="f4")
    frames = []
    with h5py.File(path, "w") as h:
        for i, theta in enumerate([0, 0.4, np.pi, -1.7, 2.1, 0.02]):
            c, s = np.cos(theta), np.sin(theta)
            rot = np.array([[c,-s,0],[s,c,0],[0,0,1]]) @ np.array([[1,0,0],[0,c,-s],[0,s,c]])
            f = (xyz @ rot + [i*1.1, -i*3, i/2]).astype("f4")
            if gaps and i == 1:
                f[2] = np.nan
            if gaps and i == 5:
                f[:] = np.nan
            h[str(i+1)] = f
            frames.append(f)
    return np.stack(frames)


@pytest.mark.parametrize("source", ["stream", "resident", "http"])
def test_rigid_motion_and_restoration(launcher, tmp_path, source):
    path = tmp_path / "motion.cndb"
    xyz = rotating(path)
    script = (r"""
        set m [mol new $env(SOURCE) type cndb waitfor all]
        display update ui
        proc go {m i} {molinfo $m set frame $i}
    """ if source == "resident" else r"""
        set m [::cndb::open $env(SOURCE)]
        proc go {m i} {::cndb::frame $m $i}
    """) + r"""
        set sel [atomselect $m all]
        set f [open coords.bin wb]
        proc save {m i} {
            go $m $i
            puts -nonewline $::f [binary format f* [concat {*}[::cndb::displayXYZ $m $::sel]]]
        }
        ::cndb::alignment $m RMSD
        foreach i {0 1 2 3 4 5} {save $m $i}
        ::cndb::smooth $m 2
        foreach i {0 2 4 1 5} {save $m $i}
        ::cndb::alignment $m RMSD 2
        foreach i {0 1 2 3 4 5} {save $m $i}
        if {![catch {::cndb::alignment $m RMSD 6}]} {error "Bad reference accepted"}
        ::cndb::smooth $m 0
        ::cndb::alignment $m {Center of mass} 0
        foreach i {0 1 2 3 4 5} {save $m $i}
        ::cndb::alignment $m Original
        foreach i {0 1 2 3 4 5} {save $m $i}
        close $f
        $sel delete
        puts "COUNT=[molinfo $m get numframes]"
        mol delete $m
        if {[info exists ::cndb::originalFrames($m)] || [info exists ::cndb::pose($m)]} {error "Leaked alignment"}
    """
    if source == "http":
        with range_server(path) as (url, requests):
            result = run_vmd(launcher, tmp_path, url, script)
        assert requests
    else:
        result = run_vmd(launcher, tmp_path, str(path), script)
    assert int(result["COUNT"]) == (6 if source == "resident" else 1)
    actual = np.fromfile(tmp_path / "coords.bin", "f4").reshape(-1, 5, 3)
    np.testing.assert_allclose(actual[:11], np.repeat(xyz[:1], 11, axis=0), atol=2e-6)
    np.testing.assert_allclose(actual[11:17], np.repeat(xyz[2:3], 6, axis=0), atol=2e-6)
    np.testing.assert_allclose(actual[17:23], xyz-xyz.mean(1,keepdims=True)+xyz[0].mean(0), atol=2e-6)
    np.testing.assert_array_equal(actual[23:], xyz)


def test_mask_alignment_and_stable_radius(launcher, tmp_path):
    path = tmp_path / "gaps.cndb"
    rotating(path, gaps=True)
    run_vmd(launcher, tmp_path, str(path), r"""
        set m [::cndb::open $env(SOURCE)]
        set sel [atomselect $m all]
        set shape [molinfo $m get {{rep 0}}]
        ::cndb::smooth $m 1
        foreach i {3 1 3 0 1 2 3} {
            ::cndb::frame $m $i
            if {$i==3 && [molinfo $m get {{rep 0}}] ne $shape} {error "Changed tube radius"}
        }
        ::cndb::alignment $m RMSD
        ::cndb::frame $m 1
        if {[lindex [$sel get user] 2] != 0 || abs([lindex [$sel get z] 3]-3)>1e-5} {error "Bad mask or fit"}
        ::cndb::frame $m 5
        if {[dict get [::cndb::stats $m] observed]} {error "Empty frame filled"}
        if {![catch {::cndb::alignment $m RMSD 5}]} {error "Empty reference accepted"}
        ::cndb::frame $m 3
        if {[::cndb::alignment $m] ne "RMSD 0"} {error "Lost original fit"}
        $sel delete
    """)


def test_disjoint_centers_over_http(launcher, tmp_path):
    path = tmp_path / "disjoint.cndb"
    xyz = np.full((4, 5, 3), np.nan, dtype="f4")
    xyz[0, :3] = [[1, 2, 3], [4, 2, 3], [1, 8, 3]]
    xyz[1, 3:] = [[10, -2, 17], [14, 6, 19]]
    xyz[2, 2:] = [[4, 5, 6], [7, 8, 9], [10, 11, 12]]
    with h5py.File(path, "w") as f:
        for i, frame in enumerate(xyz):
            f[str(i+1)] = frame
    with range_server(path) as (url, requests):
        run_vmd(launcher, tmp_path, url, r"""
            set m [::cndb::open $env(SOURCE)]
            set a [atomselect $m all]
            set out [open poses.bin wb]
            proc save {i} {
                ::cndb::frame $::m $i
                puts -nonewline $::out [binary format f* [concat {*}[$::a get {x y z user}]]]
            }
            ::cndb::alignment $m {Center of mass}
            save 1
            if {![catch {::cndb::alignment $m RMSD}] || [::cndb::alignment $m] ne "{Center of mass} 0"} {
                error "Disjoint RMSD changed alignment"
            }
            save 2
            ::cndb::smooth $m 1
            save 1
            save 3
            ::cndb::smooth $m 0
            ::cndb::alignment $m Original
            save 1
            close $out
            $a delete
        """)
    assert requests
    poses = np.fromfile(tmp_path / "poses.bin", "f4").reshape(5, 5, 4)
    np.testing.assert_array_equal(poses[:, :, 3], np.isfinite(xyz[[1, 2, 1, 3, 1], :, 0]))
    # No overlap uses the separate centroids. One shared site anchors frame 2.
    centered = xyz[1, 3:] - xyz[1, 3:].mean(0) + xyz[0, :3].mean(0)
    anchored = xyz[2, 2:] - xyz[2, 2] + xyz[0, 2]
    np.testing.assert_allclose(poses[0, 3:, :3], centered)
    np.testing.assert_allclose(poses[1, 2:, :3], anchored)
    np.testing.assert_allclose(poses[2, 3:, :3], (centered + anchored[1:]) / 2)
    np.testing.assert_array_equal(poses[4, 3:, :3], xyz[1, 3:])


def test_degenerate_fit_is_transactional(launcher, tmp_path):
    path = tmp_path / "line.cndb"
    rotating(path)
    with h5py.File(path, "r+") as f:
        f["4"][:] = np.arange(15).reshape(5, 3)
    run_vmd(launcher, tmp_path, str(path), r"""
        set m [mol new $env(SOURCE) type cndb waitfor all]
        display update ui
        set raw [gettimestep $m 1]
        if {![catch {::cndb::alignment $m RMSD}]} {error "Ambiguous fit accepted"}
        if {[gettimestep $m 1] ne $raw || [::cndb::alignment $m] ne "Original 0"} {error "Changed after error"}
        ::cndb::alignment $m {Center of mass}
        set sel [atomselect $m all frame 3]
        $sel moveby {1 2 3}
        set edited [gettimestep $m 3]
        if {![catch {::cndb::alignment $m Original}] || [gettimestep $m 3] ne $edited} {error "Overwrote edit"}
        $sel delete
    """)


def test_no_reflection_and_fit_before_averaging(launcher, tmp_path):
    path = tmp_path / "deformed.cndb"
    rng = np.random.default_rng(748)
    frames = rng.normal(size=(6, 23, 3)).astype("f4")
    frames[1] = frames[0] * [-1, 1, 1]  # A mirror cannot be fitted by a rotation.
    with h5py.File(path, "w") as h:
        for i, frame in enumerate(frames):
            h[str(i+1)] = frame
    run_vmd(launcher, tmp_path, str(path), r"""
        set m [::cndb::open $env(SOURCE)]
        ::cndb::alignment $m RMSD
        set out [open rotated.bin wb]
        foreach r {0 2} {
            ::cndb::smooth $m $r
            foreach i {0 1 2 3 4 5} {
                ::cndb::frame $m $i
                puts -nonewline $out [gettimestep $m 0]
            }
        }
        close $out
    """)
    result = np.fromfile(tmp_path / "rotated.bin", "f4").reshape(2, 6, 23, 3)
    centered = frames.astype(float) - frames.mean(axis=1, keepdims=True, dtype=float)
    expected = []
    for xyz in centered:
        u, _, vt = np.linalg.svd(xyz.T @ centered[0])
        r = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
        expected.append(xyz @ r + frames[0].mean(axis=0, dtype=float))
    np.testing.assert_allclose(result[0], expected, atol=1e-6)
    padded = np.pad(expected, ((2, 2), (0, 0), (0, 0)), mode="edge")
    averaged = [padded[i:i+5].mean(axis=0) for i in range(6)]
    np.testing.assert_allclose(result[1], averaged, atol=1e-6)
