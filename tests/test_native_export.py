"""Exercise the bundled Snapshot and Movie pages using VMD's real Tk event loop."""
import os
import subprocess

import h5py
import numpy as np
import pytest

from test_native_gradient import make_scene
from test_native_range import launcher, run_vmd


EXPORT_TEST = r"""
proc exportAndWait {b m name {cancel 0}} {
    set path [file join [pwd] $name]
    if {$::cndb::tools::current eq "Movie"} {file mkdir $path}
    set output [::cndb::tools::save $path]
    if {!$::cndb::tools::busy || $output eq ""} {error "Start failed: $::cndb::panel::status"}
    foreach w {nav.next avg.mode avg.radius avg.ref playback.fps playback.mode playback.reverse} {
        if {![$b.$w instate disabled]} {error "$w active during export"}
    }
    if {$cancel} {after 0 [list $b.output.actions.cancel invoke]}
    vwait ::cndb::tools::busy
    if {[$b.output.actions.go instate disabled] || [$b.nav.next instate disabled] ||
        [::cndb::movie::busy] || [molinfo $m get numframes] != 1 ||
        [dict get [::cndb::stats $m] position] != 1 || $::cndb::panel::position != 1} {
        error "Controls or streamed frame not restored after $name"
    }
    if {$cancel && ![string match -nocase *cancel* $::cndb::panel::status]} {
        error "Cancel failed: $::cndb::panel::status"
    }
    if {[::cndb::smooth $m] != 1 || [mol smoothrep $m 0] != 1 || [$b.avg.radius instate disabled]} {
        error "Smoothing not restored after $name"
    }
    if {[mol showrep $m 0] || ![info exists ::cndb::rgb::handles($m)] ||
        ![graphics $m exists [lindex $::cndb::rgb::handles($m) 1]]} {
        error "Live track not restored after $name"
    }
    puts "$name: $::cndb::panel::status"
}

after 300 {
set resultFile [open export-result.txt w]
if {[catch {
    menu cndb_quick on
    update
    set b .cndb_stream.body
    set ::cndb::panel::source $env(TEST_INPUT)
    $b.inspect invoke
    update
    set m $::cndb::panel::molecule
    if {$::cndb::panel::smoothView} {
        set ::cndb::panel::scaleName BWR
        event generate $b.legend.scale <<ComboboxSelected>>
        if {[lindex $::cndb::rgb::colors($m) 0] ne [colorinfo rgb [colorinfo num]] ||
            $::cndb::panel::scalePending ne ""} {error "Scale selector did not refresh synchronously"}
        color scale method RWB
        update
        if {[$b.legend.scale get] ne "RWB"} {error "Panel ignored VMD scale change"}
    }
    ::cndb::panel::seek 1
    $b.avg.mode set "Center of mass"
    event generate $b.avg.mode <<ComboboxSelected>>
    update
    set high [lrepeat 9 9]
    ::cndb::tracks::overlay $m [dict create levels $high signals $high nonzero 9 chr chr1 label test]
    axes location off
    display update ui

    $b.title.snapshot invoke
    update
    set q $b.output.quality
    if {![winfo ismapped $q] || [winfo ismapped $b.output.range] ||
        [list [$q.width get] [$q.height get] [$q.sky get] [$q.aa get]] ne {1000 1000 1.3 12}} {
        error "Unexpected snapshot controls or defaults"
    }
    foreach {key value} {width 192 height 160 aa 2} {
        $q.$key delete 0 end
        $q.$key insert 0 $value
    }
    # A typed edit, without Return or changing focus, must reach the renderer.
    $b.avg.radius set 1
    $b.avg.ref delete 0 end
    $b.avg.ref insert 0 3
    exportAndWait $b $m "single frame.png"
    if {[::cndb::alignment $m] ne "{Center of mass} 3"} {error "Snapshot lost the reference"}

    $b.title.movie invoke
    update
    if {![winfo ismapped $b.output.range] || ![winfo ismapped $b.output.actions.mp4]} {
        error "Missing movie controls"
    }
    foreach {key value} {first 0 last 4 stride 2 fps 6} {
        $b.output.range.$key delete 0 end
        $b.output.range.$key insert 0 $value
    }
    set ::cndb::tools::mp4 0
    exportAndWait $b $m cancelled 1
    ::cndb::panel::applyAverage $m 0
    $b.avg.radius set 1
    exportAndWait $b $m sequence
    if {[::cndb::alignment $m] ne "{Center of mass} 3"} {error "Movie lost the reference"}
    if {[::cndb::movie::encoder] ne ""} {
        $b.output.actions.mp4 invoke
        exportAndWait $b $m video
    }
    puts $resultFile EXPORT_PASS
} why]} {puts $resultFile "EXPORT_ERROR $why $::errorInfo"}
close $resultFile
quit
}
"""


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_native_export(tmp_path, launcher):
    image = pytest.importorskip("PIL.Image")
    path = tmp_path / "rotating.cndb"
    with h5py.File(path, "w") as hdf:
        x = np.arange(-4, 5, dtype="f4")
        hdf["types"] = np.array(["A1"] * 5 + ["B1"] * 4, dtype="S2")
        for i, angle in enumerate(np.linspace(0, np.pi / 2, 5), 1):
            hdf[str(i)] = np.column_stack((x * np.cos(angle), x * np.sin(angle), x * 0))

    script = tmp_path / "export.tcl"
    script.write_text(EXPORT_TEST)
    env = dict(HOME=str(tmp_path), PATH="/usr/bin:/bin:/usr/sbin:/sbin", TEST_INPUT=str(path))
    log = tmp_path / "vmd.log"
    with log.open("w") as out, subprocess.Popen(
        [str(launcher), "-e", str(script)], cwd=tmp_path, env=env,
        stdin=subprocess.PIPE, stdout=out, stderr=subprocess.STDOUT,
    ) as process:
        try:
            code = process.wait(timeout=60)
        except subprocess.TimeoutExpired:
            process.kill()
            raise
    status = tmp_path / "export-result.txt"
    assert code == 0 and status.exists(), log.read_text()
    assert status.read_text().strip() == "EXPORT_PASS", status.read_text()

    def read_png(filename):
        with image.open(filename) as png:
            assert png.format == "PNG" and png.size == (192, 160)
            return np.array(png.convert("RGB"))

    still = read_png(tmp_path / "single frame.png")
    frames = sorted((tmp_path / "sequence").glob("CNDB-*/frame-*.png"))
    assert len(frames) == 3 and not list((tmp_path / "sequence").rglob("*.mp4")), log.read_text()
    # Geometry distinguishes real seeks from sampling noise on a stale scene.
    first, middle, last = map(read_png, frames)
    for rgb in (still, first, middle, last):
        assert np.count_nonzero(rgb[:, :, 1].astype(int) - rgb[:, :, 0] > 30) > 40
    for rgb, horizontal in ((first, True), (last, False)):
        ys, xs = np.where(rgb.min(axis=2) < 200)
        assert (np.ptp(xs) > np.ptp(ys)) == horizontal
    if (tmp_path / "video").exists():
        movie, = (tmp_path / "video").glob("CNDB-*/movie.mp4")
        assert movie.read_bytes()[4:8] == b"ftyp"
        assert len(list(movie.parent.glob("frame-*.png"))) == 3


def test_native_scale_matches_index_during_motion_and_snapshot(tmp_path, launcher):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        # Exercise the RGB path even with VMD's text-only display.
        set ::cndb::panel::smoothView 1
        set m [::cndb::open $env(SOURCE)]
        set b [::cndb::open $env(SOURCE)]
        ::cndb::tracks::overlay $b [::cndb::tracks::local $b track.bedgraph chr1 bedgraph]
        set track $::cndb::rgb::colors($b)
        set batches 0
        proc countBatch {cmd op} {
            if {[lindex $cmd 2] eq "spheretube"} {incr ::batches}
        }
        trace add execution graphics enter countBatch
        proc checkScale {m} {
            set first [colorinfo num]
            set span [expr {[colorinfo max]-$first-1}]
            for {set i 0} {$i < 10} {incr i} {
                if {[lindex $::cndb::rgb::colors($m) $i] ne [colorinfo rgb [expr {$first+$span*$i/9}]]} {
                    error "Index and native colors diverged at $i"
                }
            }
        }
        color scale method BWR
        color scale midpoint 0.4
        update
        checkScale $m
        if {$batches != 1} {error "Expected one coalesced redraw, got $batches"}
        ::cndb::rgb::paint $m motion
        color scale method GWB
        update
        checkScale $m
        if {$batches != 1 || ![mol showrep $m 0]} {error "Scale change interrupted playback"}
        ::cndb::rgb::restoreStill $m
        if {$batches != 2} {error "Pause did not restore Index"}
        color scale method RWB
        ::cndb::rgb::exportScene immediate.dat
        checkScale $m
        update
        if {$batches != 4 || $track ne $::cndb::rgb::colors($b)} {
            error "Duplicate redraw or changes to the other track"
        }
        trace remove execution graphics enter countBatch
    """)


def test_movie_rounds_every_visible_chromosome_and_restores_after_cancel(tmp_path, launcher):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        axes location off
        set ::cndb::panel::smoothView 1
        set a [::cndb::open $env(SOURCE)]
        set b [::cndb::open $env(SOURCE)]
        set hidden [::cndb::open $env(SOURCE)]
        mol off $hidden
        ::cndb::frame $b 1
        ::cndb::tracks::overlay $b [::cndb::tracks::local $b track.bedgraph chr1 bedgraph]
        set marker [graphics $b sphere {1 2 3} radius 0.1]
        proc saveScene {path} {
            ::cndb::rgb::exportScene $path
            ::cndb::render::roundTubes $path
        }
        saveScene still.dat
        proc done {ok msg} {set ::success $ok}
        foreach cancel {0 1} {
            # Drive the render and cleanup phases without starting FFmpeg.
            array set ::cndb::movie::job [list id 1 mol $a phase render original 0 done done \
                count 1 total 1 dir [pwd] resident 0 ffmpeg "" cancelled 0]
            saveScene movie-$cancel.dat
            ::cndb::frame $a 1
            saveScene next-$cancel.dat
            if {[info exists ::cndb::rgb::handles($b)] || ![mol showrep $b 0] ||
                [molinfo $hidden get drawn]} {error "Wrong mesh visibility during movie"}
            set ::cndb::movie::job(phase) seek
            if {$cancel} {::cndb::movie::cancel}
            ::cndb::movie::advance 1
            if {$success == $cancel || [dict get [::cndb::stats $a] position] != 0 ||
                [dict get [::cndb::stats $b] position] != 1 || ![graphics $b exists $marker]} {
                error "Movie modified the scene"
            }
            foreach m [list $a $b] {
                if {[mol showrep $m 0] || ![graphics $m exists [lindex $::cndb::rgb::handles($m) 1]]} {
                    error "Live preview not restored for $m"
                }
            }
        }
    """)
    scene = (tmp_path / "still.dat").read_bytes()
    assert scene.count(b"CustomNewTube") == 2 and b"FCylinder" in scene
    for cancel in (0, 1):
        assert (tmp_path / f"movie-{cancel}.dat").read_bytes() == scene
        assert (tmp_path / f"next-{cancel}.dat").read_bytes().count(b"CustomNewTube") == 2
