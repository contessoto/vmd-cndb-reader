"""Exercise the bundled Snapshot and Movie pages using VMD's real Tk event loop."""
import os
import subprocess

import h5py
import numpy as np
import pytest

from test_native_range import launcher


EXPORT_TEST = r"""
proc exportAndWait {b m name {cancel 0}} {
    set path [file join [pwd] $name]
    if {$::cndb::tools::current eq "Movie"} {file mkdir $path}
    set output [::cndb::tools::save $path]
    if {!$::cndb::tools::busy || $output eq ""} {error "Start failed: $::cndb::panel::status"}
    if {![$b.nav.next instate disabled]} {error "Navigation active during export"}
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
    ::cndb::panel::seek 1
    ::cndb::panel::applyAverage $m 1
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
    exportAndWait $b $m "single frame.png"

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
    exportAndWait $b $m sequence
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
