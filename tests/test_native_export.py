"""Exercise the bundled Snapshot and Movie pages using VMD's real Tk event loop."""
import os
from pathlib import Path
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
    foreach w {nav.next avg.mode avg.radius avg.ref playback.fps playback.mode playback.reverse output.images output.both output.dat output.actions.format} {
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
    set actions $b.output.actions
    if {![$b.output.dat instate selected] || ![winfo ismapped $actions.note] ||
        [winfo ismapped $actions.format] || [winfo ismapped $actions.mp4] ||
        [winfo ismapped $b.output.range.fps] || [$actions.go cget -text] ne "Export .dat only…"} {
        error "Movie must start in scene-only mode"
    }
    $b.output.images invoke
    update
    if {![winfo ismapped $b.output.range] || ![winfo ismapped $actions.mp4] ||
        ![winfo ismapped $actions.format] || [$actions.format get] ne "TGA"} {
        error "Missing movie controls"
    }
    $actions.format set PNG
    event generate $actions.format <<ComboboxSelected>>
    foreach {key value} {first 0 last 4 stride 2} {
        $b.output.range.$key delete 0 end
        $b.output.range.$key insert 0 $value
    }
    $b.output.range.fps delete 0 end
    if {[$actions.mp4 instate selected]} {
        if {![winfo ismapped $b.output.range.fps]} {error "Missing MP4 frame rate"}
        file mkdir invalid
        if {[::cndb::tools::save [file normalize invalid]] ne "" ||
            $::cndb::panel::status ne "Enter a positive frame rate."} {error "MP4 accepted blank FPS"}
        $actions.mp4 invoke
        update
    }
    if {[winfo ismapped $b.output.range.fps]} {error "Image-only sequence prompted for FPS"}
    exportAndWait $b $m cancelled 1
    ::cndb::panel::applyAverage $m 0
    $b.avg.radius set 1
    exportAndWait $b $m sequence
    if {[::cndb::alignment $m] ne "{Center of mass} 3"} {error "Movie lost the reference"}
    if {[::cndb::movie::encoder] ne ""} {
        $b.output.actions.mp4 invoke
        update
        if {![winfo ismapped $b.output.range.fps]} {error "MP4 did not restore FPS input"}
        $b.output.range.fps insert 0 6
        exportAndWait $b $m video
    }
    set camera [molinfo $m get {rotate_matrix scale_matrix center_matrix global_matrix}]
    $b.output.both invoke
    update
    if {![winfo ismapped $b.output.images] || ![winfo ismapped $b.output.dat] ||
        [$b.output.actions.go cget -text] ne "Export PNG + .dat…"} {error "Combined controls"}
    set prepared 0
    proc countScene {cmd op} {incr ::prepared}
    trace add execution ::cndb::render::prepareScene enter countScene
    exportAndWait $b $m "both formats"
    trace remove execution ::cndb::render::prepareScene enter countScene
    if {$prepared != 3 || ![string match "*3 PNG frames and 3 Tachyon .dat*" $::cndb::panel::status]} {
        error "Combined output $prepared: $::cndb::panel::status"
    }
    # Cancel once the DAT exists and the renderer has started.
    proc cancelRender {cmd resultCode result op} {after 0 ::cndb::tools::cancel}
    trace add execution ::cndb::render::start leave cancelRender
    exportAndWait $b $m "both cancelled"
    trace remove execution ::cndb::render::start leave cancelRender
    if {![string match "*0 PNG frames and 1 Tachyon .dat*" $::cndb::panel::status]} {
        error "Lost scene during cancellation: $::cndb::panel::status"
    }
    foreach format {TGA BMP PPM} {
        if {$format ne "TGA"} {
            $b.output.images invoke
            set ::cndb::tools::mp4 0
        }
        $actions.format set $format
        event generate $actions.format <<ComboboxSelected>>
        exportAndWait $b $m "native $format"
    }
    $b.output.dat invoke
    update
    if {![winfo ismapped $b.output.dat] || [winfo ismapped $b.output.actions.mp4] ||
        [winfo ismapped $b.output.range.fps] || [winfo ismapped $actions.format]} {error "DAT controls"}
    # A scene export must work without a renderer, encoder or valid FPS.
    set ::cndb::tools::fps ""
    set renderer [open renderer-path.txt w]
    puts $renderer [::cndb::render::executable]
    close $renderer
    rename ::cndb::render::executable ::savedRenderer
    rename ::cndb::movie::encoder ::savedEncoder
    exportAndWait $b $m "cluster scenes"
    if {![string match "*3 Tachyon .dat files*" $::cndb::panel::status] ||
        [molinfo $m get {rotate_matrix scale_matrix center_matrix global_matrix}] ne $camera} {
        error "DAT export failed: $::cndb::panel::status"
    }
    exportAndWait $b $m datcancel 1
    # Interrupt the next scene after one frame has been safely published.
    proc failSecond {command op} {
        if {[lindex $command 2] == 2} {error "simulated scene failure"}
    }
    trace add execution ::cndb::render::saveScene enter failSecond
    exportAndWait $b $m interrupted
    trace remove execution ::cndb::render::saveScene enter failSecond
    if {![string match "*simulated scene failure*1 Tachyon .dat*" $::cndb::panel::status]} {
        error "Incorrect progress on failure"
    }
    rename ::savedRenderer ::cndb::render::executable
    rename ::savedEncoder ::cndb::movie::encoder
    $b.title.snapshot invoke
    update
    if {[winfo ismapped $b.output.dat] || [winfo ismapped $b.output.images]} {error "Movie option leaked into Snapshot"}
    $b.title.movie invoke
    if {![$b.output.dat instate selected]} {error "Lost DAT selection"}
    $b.output.images invoke
    update
    if {![winfo ismapped $b.output.actions.mp4] || [winfo ismapped $b.output.range.fps] != $::cndb::tools::mp4} {
        error "Image controls did not return"
    }
    puts $resultFile EXPORT_PASS
} why]} {puts $resultFile "EXPORT_ERROR $why $::errorInfo"}
close $resultFile
quit
}
"""


def run_gui_export(tmp_path, launcher, path, program):
    script = tmp_path / "export.tcl"
    script.write_text(program)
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
    return log


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_export_empty_opener_and_disjoint_masks(tmp_path, launcher):
    path = tmp_path / "missing.cndb"
    frames = np.full((5, 6, 3), np.nan, dtype="f4")
    triangle = np.array([[0, 0, 0], [3, 0, 0], [0, 3, 0]])
    for i in range(1, 5):
        offset = 0 if i < 3 else 3
        frames[i, offset:offset+3] = triangle + [10*i, 0, 0]
    with h5py.File(path, "w") as hdf:
        for i, frame in enumerate(frames):
            hdf[str(i+1)] = frame

    run_gui_export(tmp_path, launcher, path, r"""
        # Inspect coordinates at the actual scene write, before VMD restores frame zero.
        proc checkCenter {command op} {
            set i [lindex $command 2]
            if {[::cndb::smooth $::m] != ($::mode eq "smoothed")} {error "Wrong smoothing radius"}
            set atoms [atomselect $::m {user > 0.5}]
            try {
                if {[$atoms num] != ($i ? 3 : 0)} {error "Wrong mask at $i"}
                if {!$i} {return}
                set x [expr {$::mode eq "raw" ? 10*$i+1 : 11}]
                if {[veclength [vecsub [measure center $atoms weight mass] [list $x 1 0]]] > 1e-5} {
                    error "Unexpected center in $::mode at $i"
                }
            } finally {$atoms delete}
        }
        after 300 {
            set resultFile [open export-result.txt w]
            if {[catch {
                menu cndb_quick on
                update
                set b .cndb_stream.body
                trace add execution ::cndb::render::saveScene enter checkCenter
                foreach mode {default smoothed raw} {
                    $b.title.source invoke
                    set ::cndb::panel::source $env(TEST_INPUT)
                    $b.inspect invoke
                    update
                    set m $::cndb::panel::molecule
                    $b.title.movie invoke
                    if {$mode eq "smoothed"} {$b.avg.radius set 1}
                    if {$mode eq "raw"} {
                        $b.avg.mode set Original
                        event generate $b.avg.mode <<ComboboxSelected>>
                    }
                    file mkdir $mode
                    set dir [::cndb::tools::save [file normalize $mode]]
                    if {$::cndb::tools::busy} {vwait ::cndb::tools::busy}
                    if {![string match "Sequence complete.*" $::cndb::panel::status] ||
                        [llength [glob -nocomplain [file join $dir *.dat]]] != 5 ||
                        [dict get [::cndb::stats $m] position] != 0} {
                        error "$mode failed: $::cndb::panel::status"
                    }
                    if {$mode ne "raw" && [::cndb::alignment $m] ne "{Center of mass} 1"} {
                        error "Wrong automatic reference"
                    }
                }
                puts $resultFile EXPORT_PASS
            } why]} {puts $resultFile "EXPORT_ERROR $why $::errorInfo"}
            close $resultFile
            quit
        }
    """)


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_native_export(tmp_path, launcher):
    image = pytest.importorskip("PIL.Image")
    path = tmp_path / "rotating.cndb"
    with h5py.File(path, "w") as hdf:
        x = np.arange(-4, 5, dtype="f4")
        hdf["types"] = np.array(["A1"] * 5 + ["B1"] * 4, dtype="S2")
        for i, angle in enumerate(np.linspace(0, np.pi / 2, 5), 1):
            hdf[str(i)] = np.column_stack((x * np.cos(angle), x * np.sin(angle), x * 0))
    log = run_gui_export(tmp_path, launcher, path, EXPORT_TEST)

    def read_png(filename):
        with image.open(filename) as png:
            assert png.format == "PNG" and png.size == (192, 160)
            return np.array(png.convert("RGB"))

    still = read_png(tmp_path / "single frame.png")
    frames = sorted((tmp_path / "sequence").glob("CNDB-*/frame-*.png"))
    assert len(frames) == 3 and not list((tmp_path / "sequence").rglob("*.mp4")), log.read_text()
    assert not list((tmp_path / "sequence").rglob("*.dat"))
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

    for fmt in ("TGA", "BMP", "PPM"):
        native, = (tmp_path / f"native {fmt}").glob("CNDB-*")
        assert not list(native.glob("*.png"))
        assert len(list(native.glob("*.dat"))) == (3 if fmt == "TGA" else 0)
        assert (native / "movie.mp4").exists() == (fmt == "TGA" and (tmp_path / "video").exists())
        for frame in frames:
            with image.open(native / frame.with_suffix("." + fmt.lower()).name) as raster:
                assert raster.format == fmt and raster.size == (192, 160)
                assert np.abs(np.asarray(raster, dtype=float) - read_png(frame)).mean() < 3.0

    scenes, = (tmp_path / "cluster scenes").glob("CNDB-*")
    both, = (tmp_path / "both formats").glob("CNDB-*")
    assert len(list(both.glob("*.png"))) == len(list(both.glob("*.dat"))) == 3
    assert (both / "movie.mp4").exists() == (tmp_path / "video").exists()
    cancelled, = (tmp_path / "both cancelled").glob("CNDB-*")
    assert [p.name for p in cancelled.iterdir()] == ["frame-000000.dat"]
    assert (cancelled / "frame-000000.dat").read_bytes() == (both / "frame-000000.dat").read_bytes()
    assert sorted(p.name for p in scenes.iterdir()) == [f"frame-{i:06d}.dat" for i in range(3)]
    assert not any(p.is_file() for p in (tmp_path / "datcancel").rglob("*"))
    incomplete, = (tmp_path / "interrupted").glob("CNDB-*")
    assert [p.name for p in incomplete.iterdir()] == ["frame-000000.dat"]
    renderer = Path((tmp_path / "renderer-path.txt").read_text().strip())
    for i, path in enumerate(sorted(scenes.iterdir())):
        data = path.read_text()
        assert data == (both / path.name).read_text()
        combined = read_png(both / path.with_suffix(".png").name)
        assert np.abs(combined.astype(float) - read_png(frames[i])).mean() < 3.0
        assert data.startswith(f"# CNDB trajectory position {2*i} (zero-based)\n")
        assert "Resolution 192 160\n" in data and "Antialiasing 2\n" in data
        assert "Shader_Mode Full\n" in data and data.rstrip().endswith("End_Scene")
        assert "FCylinder\n" in data and str(tmp_path) not in data
        command = data.splitlines()[1].split()
        assert command[:3] == ["#", "tachyon", path.name]
        assert command[3:8] == ["-fullshade", "-auto_skylight", "1.3", "-aasamples", "2"]
        # VMD has exited. Render each file in a separate directory and
        # compare the track and camera against the local PNG sequence.
        folder = tmp_path / f"worker-{i}"
        folder.mkdir()
        (folder / path.name).write_bytes(path.read_bytes())
        subprocess.run([renderer, *command[2:]], cwd=folder, check=True, timeout=25,
                       capture_output=True)
        with image.open(folder / path.with_suffix(".tga").name) as targa:
            original = read_png(frames[i])
            assert targa.size == (192, 160)
            assert np.abs(np.asarray(targa, dtype=float) - original).mean() < 3.0


def test_truncated_scene_is_not_published(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), r"""
        rename ::cndb::rgb::exportScene ::originalExporter
        proc ::cndb::rgb::exportScene {scene} {
            set out [::open $scene w]
            puts $out "Begin_Scene\nResolution 100 100\nCamera\n  Zoom 0.333333\nEnd_Camera"
            close $out
        }
        file mkdir scenes
        if {![catch {::cndb::render::saveScene scenes/frame-000000.dat 0 100 100 1.3 12} why]
            || $why ne "Incomplete Tachyon scene."} {error "Unexpected result $why"}
    """)
    assert not list((tmp_path / "scenes").iterdir())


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
                count 1 total 1 dir [pwd] resident 0 ffmpeg "" datOnly 0 keepDAT 0 imageType PNG cancelled 0]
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
