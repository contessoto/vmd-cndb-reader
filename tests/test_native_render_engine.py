"""Run full-shade exports and cancellation through the VMD-bundled renderer."""
import numpy as np
import pytest

from test_native_range import launcher, run_vmd


SCENE = r"""
    set m [mol new $env(SOURCE) waitfor all]
    mol modstyle 0 $m VDW 1 24
    mol modcolor 0 $m ColorID 1
    mol modmaterial 0 $m AOChalky
    set atoms [atomselect $m all]
    $atoms set radius 0.5
    axes location off
    color Display Background white
    display projection Orthographic
    display resize 900 450
    display resetview
    display update ui
    set dir [pwd]
    set camera [molinfo $m get {center_matrix rotate_matrix scale_matrix global_matrix}]
    set calls 0
    proc completed {tag success message} {
        incr ::calls
        set ::result [list $tag $success $message]
    }
"""


def xyz(path):
    path.write_text("3\ncamera fixture\nC -4 0 0\nC 0 0 0\nC 4 0 0\n")
    return str(path)


def test_tachyon_framing_and_paths(launcher, tmp_path):
    image = pytest.importorskip("PIL.Image")
    target = tmp_path / "figures [chr] ; one"
    target.mkdir()
    (target / "square.png").write_bytes(b"old")
    run_vmd(launcher, tmp_path, xyz(tmp_path / "fixture.xyz"), SCENE + r"""
        foreach {tag width height aa} {square 1000 1000 12 portrait 310 620 2 landscape 620 310 2} {
            set dest [file join $dir {figures [chr] ; one} $tag.png]
            ::cndb::render::start $dest $width $height 1.3 $aa [list completed $tag]
            if {[pwd] ne $dir} {error "Working directory changed"}
            vwait ::result
            if {$::result ne [list $tag 1 $dest]} {error "Export failed $::result"}
            if {[display get size] ne {900 450} ||
                [molinfo $m get {center_matrix rotate_matrix scale_matrix global_matrix}] ne $camera} {
                error "Export changed the viewport or camera"
            }
        }
        if {$calls != 3} {error "Unexpected callback count"}
    """)
    for name, size in [("square", (1000, 1000)), ("portrait", (310, 620)), ("landscape", (620, 310))]:
        with image.open(target / f"{name}.png") as picture:
            assert picture.format == "PNG" and picture.size == size
            y, x = np.where(np.asarray(picture).min(axis=2) < 180)
            # All three spheres stay visible and fully inside the viewport.
            assert 0 < x.min() < size[0] * 0.4 and size[0] * 0.6 < x.max() < size[0] - 1
            assert 0 < y.min() < y.max() < size[1] - 1
            assert np.count_nonzero(np.diff(np.unique(x)) > 1) == 2
    assert len(list(target.iterdir())) == 3


def test_cancel_and_reject_invalid_options(launcher, tmp_path):
    original = tmp_path / "existing.png"
    original.write_bytes(b"keep")
    run_vmd(launcher, tmp_path, xyz(tmp_path / "fixture.xyz"), SCENE + r"""
        set dest [file join $dir existing.png]
        foreach params {{0 400 1.3 12} {1000 -1 1.3 12} {100000 400 1.3 12}
                        {400 400 NaN 12} {400 400 1.3 0} {400 400 1.3 2.5}} {
            if {![catch {::cndb::render::start $dest {*}$params [list completed invalid]}]} {
                error "Accepted invalid values $params"
            }
        }
        ::cndb::render::start $dest 1000 1000 1.3 12 [list completed cancel]
        if {![catch {::cndb::render::start $dest 64 64 1.3 2 [list completed duplicate]}]} {
            error "Started a concurrent job"
        }
        ::cndb::render::cancel
        vwait ::result
        if {$::result ne [list cancel 0 {Render cancelled}] || $calls != 1} {
            error "Unexpected cancellation response $::result"
        }
        if {[::cndb::render::cancel]} {error "Renderer still busy"}
    """)
    assert original.read_bytes() == b"keep"
