"""Drive VMD Main's animation commands against both streamed and resident data."""
import os
import subprocess

import h5py
import numpy as np
import pytest

from test_native_range import launcher


PLAYBACK = r"""
proc pump {{ms 30}} {
    display update ui
    after $ms {set ::tick 1}
    vwait ::tick
    update
}
proc awaitState {condition} {
    set deadline [expr {[clock milliseconds] + 4000}]
    while {![uplevel 1 [list expr $condition]]} {
        if {[clock milliseconds] > $deadline} {
            error "Timeout for $condition (position=$::cndb::panel::position, playing=$::cndb::panel::playing)"
        }
        pump
    }
}
# The test trajectory translates by one unit per axis and frame.
proc checkDefaults {b m} {
    if {[$b.playback.mode get] ne "Once" || $::cndb::panel::reverse ||
        [$b.playback.first get] != 0 || [$b.playback.last get] != 19 ||
        [$b.avg.mode get] ne "Center of mass" || [$b.avg.ref get] ne "0" ||
        [::cndb::alignment $m] ne "{Center of mass} 0"} {error "Unexpected trajectory defaults"}
    ::cndb::panel::seek 0
    set atoms [atomselect $m all]
    set center [measure center $atoms weight mass]
    $b.nav.play invoke
    for {set i 1} {$i <= 19} {incr i} {
        if {$::cndb::panel::position != $i ||
            [veclength [vecsub [measure center $atoms weight mass] $center]] > 1e-5} {
            error "Drift or skipped frame at $i"
        }
        if {$i == 19} {break}
        after cancel $::cndb::panel::pending
        ::cndb::panel::playTick
    }
    if {$::cndb::panel::playing || $::cndb::panel::pending ne ""} {error "Once did not stop"}
    $b.title.movie invoke
    if {[$b.output.range.first get] != 0 || [$b.output.range.last get] != 19 ||
        [$b.output.range.stride get] != 1} {error "Movie did not cover all frames"}
    $b.title.source invoke
    # The raw-coordinate checks below deliberately opt out of centering.
    $b.avg.mode set Original
    event generate $b.avg.mode <<ComboboxSelected>>
    ::cndb::panel::attach $m
    if {[::cndb::alignment $m] ne "Original 0" || [lindex [$atoms get x] 0] != 19} {
        error "Lost the original coordinates or reset an explicit choice"
    }
    $atoms delete
    ::cndb::panel::seek 0
    pump
}

# Drive the scheduled callback without depending on desktop refresh speed.
proc checkPanelPlayback {b} {
    upvar #0 ::cndb::panel::pending pending ::cndb::panel::position pos ::cndb::panel::playing playing
    set row $b.playback
    if {![winfo ismapped $row] || [$row.first get] != 0 || [$row.last get] != 19} {
        error "Panel did not initialize the full trajectory"
    }
    set ::cndb::panel::playFPS 25
    set ::cndb::panel::playFirst 3
    set ::cndb::panel::playLast 5
    foreach {mode reverse expected} {
        Once 0 {3 4 5}
        Once 1 {5 4 3}
        Loop 0 {3 4 5 3 4}
        Loop 1 {5 4 3 5 4}
        Ping-pong 0 {3 4 5 4 3 4}
        Ping-pong 1 {5 4 3 4 5 4}
    } {
        ::cndb::panel::seek 0
        $row.mode set $mode
        if {$::cndb::panel::reverse != $reverse} {$row.reverse invoke}
        $b.nav.play invoke
        set seen [list $pos]
        foreach step [lrange $expected 1 end] {
            if {!$playing || $pending eq ""} {error "Timer lost during $mode after $seen"}
            after cancel $pending
            ::cndb::panel::playTick
            lappend seen $pos
        }
        if {$seen ne $expected || $playing != ($mode ne "Once")} {error "$mode wanted $expected, saw $seen"}
        if {$playing} {$b.nav.play invoke}
        if {$pending ne "" || $playing} {error "$mode left playback running"}
    }
    # Commit a typed radius at Play, then change it without stopping.
    set ::cndb::panel::playMode Loop
    $b.avg.radius set 2
    $b.nav.play invoke
    if {!$playing || [::cndb::smooth $::cndb::panel::molecule] != 2} {error "Play lost smoothing edit"}
    event generate $b.avg.radius <<Increment>>
    if {!$playing || $pending eq "" || [::cndb::smooth $::cndb::panel::molecule] != 3} {
        error "Smoothing interrupted playback"
    }
    $b.avg.radius set 0
    $b.nav.play invoke
    # A one-frame range must not spin even if the user requested looping.
    $row.mode set Loop
    set ::cndb::panel::playFirst 5
    $b.nav.play invoke
    if {$pos != 5 || $playing || $pending ne ""} {error "One-frame range looped"}
    set ::cndb::panel::playFirst 6
    $b.nav.play invoke
    if {$playing || $pos != 5} {error "Accepted descending interval"}
    set ::cndb::panel::playFirst 0
    set ::cndb::panel::playLast 19
    set ::cndb::panel::playFPS 0
    $b.nav.play invoke
    if {$playing || $pos != 5} {error "Accepted zero FPS"}
    set ::cndb::panel::playFPS 10
    $row.mode set Once
    if {$::cndb::panel::reverse} {$row.reverse invoke}
    ::cndb::panel::seek 0
    $b.nav.play invoke
    animate pause
    awaitState {!$::cndb::panel::playing}
    ::cndb::panel::seek 0
    pump
}
proc verifyStream {m position} {
    set stats [::cndb::stats $m]
    set site [atomselect $m {index 0}]
    set x [lindex [$site get x] 0]
    $site delete
    if {[molinfo $m get numframes] != 1 || [dict get $stats position] != $position ||
        $::cndb::panel::position != $position || $x != $position} {
        error "Expected one resident frame at position $position, got x=$x and $stats"
    }
}
proc pauseStream {m} {
    animate pause
    awaitState {!$::cndb::panel::playing}
    set paused $::cndb::panel::position
    pump 300
    verifyStream $m $paused
    if {[info exists ::cndb::rgb::moving($m)] || ![info exists ::cndb::rgb::handles($m)]} {
        error "Pause did not restore the RGB curve"
    }
}
after 300 {
    set result [open playback-result.txt w]
    if {[catch {
        menu cndb_stream on
        update
        set b .cndb_stream.body
        set ::cndb::panel::source $env(CNDB)
        $b.inspect invoke
        set m $::cndb::panel::molecule
        checkDefaults $b $m
        verifyStream $m 0
        if {[$b.nav.key cget -text] ne "Source ID   1"} {error "Lost source frame identifier"}
        # Native Trajectory > Trajectory Smoothing also drives a one-frame stream.
        mol smoothrep $m 0 2
        awaitState {[::cndb::smooth $m] == 2}
        set atoms [atomselect $m all]
        if {abs([lindex [$atoms get x] 0]-0.6) > 1e-5 ||
            [$b.avg.radius get] ne "2" || [$b.avg.summary cget -text] ne "5-frame average"} {
            error "Native smoothing missed the streaming preview"
        }
        event generate $b.avg.radius <<Increment>>
        pump
        if {[mol smoothrep $m 0] != 3 || [::cndb::smooth $m] != 3} {error "Radius not synced to VMD"}
        ::cndb::panel::applyAverage $m 0
        verifyStream $m 0
        $atoms delete
        set track [dict create levels {0 2 6 9} signals {0 4 6 7} label Test chr chr1 nonzero 3]
        ::cndb::tracks::overlay $m $track
        checkPanelPlayback $b
        animate forward
        awaitState {$::cndb::panel::playing && $::cndb::panel::position >= 2}
        if {[llength $::cndb::rgb::markers($m)] != 3} {error "Missing playback markers"}
        pauseStream $m
        animate goto end
        awaitState {$::cndb::panel::position == 19}
        verifyStream $m 19
        animate reverse
        awaitState {$::cndb::panel::playing && $::cndb::panel::position <= 17}
        pauseStream $m
        animate goto start
        awaitState {$::cndb::panel::position == 0}
        verifyStream $m 0
        animate next
        awaitState {$::cndb::panel::position == 1}
        verifyStream $m 1
        animate prev
        awaitState {$::cndb::panel::position == 0}
        verifyStream $m 0

        # A different top molecule owns the controls until we return to CNDB.
        set other [mol new $env(XYZ) waitfor all]
        animate goto end
        awaitState {[molinfo $other get frame] == 3}
        pump 200
        verifyStream $m 0
        animate goto start
        awaitState {[molinfo $other get frame] == 0}
        animate forward
        pump 250
        animate pause
        pump
        verifyStream $m 0
        mol delete $other
        mol top $m
        animate next
        awaitState {$::cndb::panel::position == 1}
        verifyStream $m 1

        # Ordinary File > New Molecule playback must not double-step.
        $b.release invoke
        mol delete $m
        set ::cndb::panel::playMode Ping-pong
        set ::cndb::panel::reverse 1
        # File > New Molecule may deliver the remaining frames after attach.
        set resident [mol new $env(CNDB) waitfor 1]
        awaitState {$::cndb::panel::molecule == $resident && $::cndb::panel::resident &&
                    $::cndb::panel::last == 19}
        if {[llength $::cndb::originalFrames($resident)] != 20} {error "Missing original frames"}
        checkDefaults $b $resident
        animate goto start
        awaitState {[molinfo $resident get frame] == 0 && $::cndb::panel::position == 0}
        if {[$b.nav.key cget -text] ne "In memory"} {error "Lost resident source label"}
        ::cndb::tracks::overlay $resident $track
        checkPanelPlayback $b
        mol smoothrep $resident 0 2
        awaitState {[::cndb::smooth $resident] == 2}
        set sel [atomselect $resident all]
        if {abs([lindex [::cndb::displayXYZ $resident $sel] 0 0]-0.6) > 1e-5 ||
            [lindex [$sel get x] 0] != 0} {error "Bad resident preview or altered coordinates"}
        $sel delete
        animate next
        awaitState {[molinfo $resident get frame] == 1 && $::cndb::panel::position == 1}
        pump 200
        if {[molinfo $resident get {numframes frame}] ne "20 1" || $::cndb::panel::playing} {
            error "Resident trajectory intercepted by the streaming controls"
        }
        for {set i 2} {$i < 14} {incr i} {
            molinfo $resident set frame $i
            pump 40
            if {![info exists ::cndb::rgb::moving($resident)] ||
                [info exists ::cndb::rgb::handles($resident)]} {error "Redrew RGB mid-animation"}
        }
        awaitState {![info exists ::cndb::rgb::moving($resident)]}
        if {![info exists ::cndb::rgb::handles($resident)] || [mol showrep $resident 0]} {
            error "Native playback left a stale preview"
        }
        puts $result PLAYBACK_PASS
    } reason]} {puts $result "PLAYBACK_ERROR $reason $::errorInfo"}
    close $result
    quit
}
"""


@pytest.mark.skipif(os.getenv("VMD_CNDB_TEST_GUI") != "1", reason="Requires a graphical session")
def test_vmd_main_playback(tmp_path, launcher):
    path = tmp_path / "movie.cndb"
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array(["A1", "A2", "B1", "B2"], dtype="S2")
        for frame in range(20):
            hdf[str(frame + 1)] = np.arange(12, dtype="f4").reshape(4, 3) + frame
    other = tmp_path / "resident.xyz"
    other.write_text("".join(f"1\nFrame {i}\nC {i} 0 0\n" for i in range(4)))
    script = tmp_path / "playback.tcl"
    script.write_text(PLAYBACK)
    env = dict(HOME=str(tmp_path), PATH="/usr/bin:/bin:/usr/sbin:/sbin",
               CNDB=str(path), XYZ=str(other))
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
    status = tmp_path / "playback-result.txt"
    assert code == 0 and status.exists(), log.read_text()
    assert status.read_text().strip() == "PLAYBACK_PASS", status.read_text()
