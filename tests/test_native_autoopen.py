"""Exercise automatic panel attachment after normal VMD molfile loads."""
import os
import subprocess

import h5py
import numpy as np
import pytest

from test_native_range import launcher


AUTOOPEN_TEST = r"""
# Run after VMD's startup script. Drive both Tcl's idle queue and VMD's
# display loop, including asynchronous reads, without user interaction.
proc settle {} {
    display update ui
    after 40 {set ::tick 1}
    vwait ::tick
    update
}
proc awaitPanel {condition} {
    set deadline [expr {[clock milliseconds] + 4000}]
    while {![uplevel 1 [list expr $condition]]} {
        if {[clock milliseconds] > $deadline} {
            error "Timed out waiting for $condition, molecules [molinfo list]"
        }
        settle
    }
}
after 300 {
set resultFile [open autoopen-result.txt w]
if {[catch {
    set win .cndb_stream
    set b $win.body
    set control [mol new $env(OTHER) waitfor all]
    settle
    if {[winfo exists $win] && [winfo ismapped $win]} {error "Panel opened for XYZ"}
    set original [molinfo $control get {numreps {rep 0} {selection 0} {color 0}}]

    set m [mol new $env(CNDB) waitfor all]
    awaitPanel {[winfo exists $b] && [winfo ismapped $b] && $::cndb::panel::molecule == $m}
    set panelID [winfo id $win]
    if {[molinfo list] ne [list $control $m] || [molinfo $m get numframes] != 5} {
        error "Ordinary load duplicated or replaced the CNDB trajectory"
    }
    molinfo $m set frame 1
    awaitPanel {$::cndb::panel::position == 1 && [$b.nav.entry get] == 1}
    $b.nav.next invoke
    awaitPanel {[molinfo $m get frame] == 2 && $::cndb::panel::position == 2}
    $b.nav.previous invoke
    awaitPanel {[molinfo $m get frame] == 1 && $::cndb::panel::position == 1}
    foreach {mode count} {a 3 b 4 all 8} {
        $b.views.$mode invoke
        awaitPanel {$::cndb::panel::view eq [string totitle $mode] &&
                    $::cndb::panel::visible eq "$count sites shown"}
    }

    # Model the background loading used by the File dialog. Do not call
    # menu, inspect or open anywhere in this test.
    set n [mol new $env(NDB)]
    awaitPanel {$::cndb::panel::molecule == $n && [molinfo $n get numframes] == 4 &&
                $::cndb::panel::last == 3}
    if {[winfo id $win] ne $panelID || ![winfo ismapped $b]} {
        error "Second trajectory did not reuse the panel"
    }
    if {[molinfo list] ne [list $control $m $n]} {error "Lost or duplicated a local molecule"}
    molinfo $n set frame 2
    awaitPanel {$::cndb::panel::position == 2}
    $b.release invoke
    settle
    if {[molinfo list] ne [list $control $m $n] ||
        [molinfo $m get {numframes frame}] ne {5 1} ||
        [molinfo $n get {numframes frame}] ne {4 2}} {
        error "Releasing local controls changed a resident trajectory"
    }
    if {$original ne [molinfo $control get {numreps {rep 0} {selection 0} {color 0}}]} {
        error "An unrelated molecule changed"
    }
    puts $resultFile AUTOOPEN_PASS
} why]} {puts $resultFile "AUTOOPEN_ERROR $why $::errorInfo"}
close $resultFile
quit
}
"""


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_automatic_panel_for_resident_trajectories(tmp_path, launcher):
    other = tmp_path / "unrelated.xyz"
    other.write_text("1\nControl\nC 0 0 0\n")
    path = tmp_path / "local chromosome.cndb"
    labels = ["A1", "A2", "A1", "B1", "B2", "B3", "B4", "NA"]
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array(labels, dtype="S2")
        for frame in range(5):
            hdf[str(10 * frame + 1)] = np.arange(24, dtype="f4").reshape(8, 3) + frame
    text = tmp_path / "second chromosome.ndb"
    with text.open("w") as out:
        for frame in range(4):
            out.write(f"MODEL {frame + 1}\n")
            for i, label in enumerate(labels, 1):
                out.write(f"CHROM {i} {label} A {i} {i} {frame} 0 {i*10-9} {i*10} 0.0\n")
            out.write("ENDMDL\n")
    script = tmp_path / "autoopen.tcl"
    script.write_text(AUTOOPEN_TEST)
    env = dict(HOME=str(tmp_path), PATH="/usr/bin:/bin:/usr/sbin:/sbin",
               OTHER=str(other), CNDB=str(path), NDB=str(text))
    log = tmp_path / "vmd.log"
    with log.open("w") as out, subprocess.Popen(
        [str(launcher), "-e", str(script)], cwd=tmp_path, env=env,
        stdin=subprocess.PIPE, stdout=out, stderr=subprocess.STDOUT,
    ) as process:
        try:
            code = process.wait(timeout=45)
        except subprocess.TimeoutExpired:
            process.kill()
            raise
    status = tmp_path / "autoopen-result.txt"
    assert code == 0 and status.exists(), log.read_text()
    assert status.read_text().strip() == "AUTOOPEN_PASS", status.read_text()
