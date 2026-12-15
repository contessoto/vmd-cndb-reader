"""Render in a real text-mode VMD and check the pixels of individual beads."""
import os
from pathlib import Path
import subprocess

import numpy as np
import pytest


SCRIPT = r"""
if {[catch {
    package require cndb_native
    set other [mol new $env(OTHER) waitfor all]
    display update ui
    set original [molinfo $other get {numreps {rep 0} {color 0} {selection 0}}]
    set palette [lmap name [colorinfo colors] {colorinfo rgb $name}]
    set m [mol new $env(CHROM) waitfor all]
    display update ui
    ::cndb::appearance $m -style Beads -color Subtypes
    ::cndb::paint $m B4 blue3
    mol off $other
    axes location off
    color Display Background white
    display projection Orthographic
    display resize 960 400
    display resetview
    scale by 2
    display update
    render TachyonInternal full.tga
    set atoms [atomselect $m all]
    $atoms set user {1 1 0 1 1 1 1 0 1}
    ::cndb::colorize $m {user > 0.5}
    display update
    render TachyonInternal filtered.tga
    $atoms set user {0 1 1 0 1 1 1 0 1}
    display update
    display update ui
    render TachyonInternal moved.tga
    foreach mode {A B Other All} {
        ::cndb::compartment $m $mode
        display update
        render TachyonInternal view-$mode.tga
    }
    # Rebuild with another set of types, preserving a user-added representation.
    mol addrep $m
    set last [expr {[molinfo $m get numreps] - 1}]
    set custom [mol repname $m $last]
    mol modstyle $last $m Points 7
    $atoms set type B2
    ::cndb::colorize $m {user > 0.5}
    ::cndb::colorize $m {user > 0.5}
    if {[molinfo $m get numreps] != 3 || [mol repindex $m $custom] < 0} {
        error "Refreshing chromatin types duplicated or lost representations"
    }
    if {$original ne [molinfo $other get {numreps {rep 0} {color 0} {selection 0}}] ||
        $palette ne [lmap name [colorinfo colors] {colorinfo rgb $name}]} {
        error "An unrelated molecule or the VMD palette changed"
    }
    $atoms delete
    puts COLOR_TEST_PASS
} reason]} {puts "COLOR_TEST_ERROR=$reason"}
quit
"""


def rendered_beads(path):
    image = pytest.importorskip("PIL.Image")
    pixels = np.asarray(image.open(path).convert("RGB"), dtype=int)
    ink = np.any(pixels < 235, axis=2)
    heights = ink.sum(axis=0)
    # The nine collinear beads are thicker than their connecting bonds.
    columns = np.flatnonzero(heights > 0.6 * heights.max())
    assert columns.size, f"Blank render: {path}"
    clusters = np.split(columns, np.flatnonzero(np.diff(columns) > 1) + 1)
    centers = np.array([int(group.mean()) for group in clusters])
    colors = np.array([np.median(pixels[ink[:, x], x], axis=0) for x in centers])
    return centers, colors


def test_native_compartment_colors_and_single_frame_mask(tmp_path):
    app = os.environ.get("VMD_CNDB_TEST_APP")
    if not app:
        pytest.skip("Set VMD_CNDB_TEST_APP to a VMD build with the CNDB reader")
    launcher = Path(app).resolve() / "Contents/MacOS/startup.command"
    other = tmp_path / "other.xyz"
    other.write_text("1\nOther molecule\nC 0 0 0\n")
    chrom = tmp_path / "compartments.ndb"
    labels = ["A1", "A2", "B1", "B2", "B3", "B4", "NA", "UN", "other"]
    chrom.write_text("MODEL 1\n" + "".join(
        f"CHROM {i+1} {label} C1 {i+1} {i} 0 0 {i*1000} {(i+1)*1000} 0.0\n"
        for i, label in enumerate(labels)
    ) + "ENDMDL\n")
    env = {"HOME": str(tmp_path), "PATH": "/usr/bin:/bin:/usr/sbin:/sbin",
           "OTHER": str(other), "CHROM": str(chrom)}
    run = subprocess.run([str(launcher), "-dispdev", "text", "-eofexit"],
                         cwd=tmp_path, env=env, input=SCRIPT, text=True,
                         capture_output=True, timeout=60)
    assert run.returncode == 0 and "COLOR_TEST_PASS" in run.stdout.splitlines(), run.stdout + run.stderr
    centers, rgb = rendered_beads(tmp_path / "full.tga")
    assert len(centers) == 9
    assert np.all(rgb[:2, 0] > rgb[:2, 2] + 25)
    assert np.all(rgb[2:6, 2] > rgb[2:6, 0] + 25)
    assert np.all(np.ptp(rgb[6:], axis=1) < 10)
    for name, indices in [("filtered", [0, 1, 3, 4, 5, 6, 8]), ("moved", [1, 2, 4, 5, 6, 8]),
                          ("view-A", [1]), ("view-B", [2, 4, 5]), ("view-Other", [6, 8]),
                          ("view-All", [1, 2, 4, 5, 6, 8])]:
        visible, _ = rendered_beads(tmp_path / f"{name}.tga")
        np.testing.assert_allclose(visible, centers[indices], atol=1)
