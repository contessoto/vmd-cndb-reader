"""Check the actual geometry and colors VMD exports, including broken backbones."""
import re

import h5py
import numpy as np
import pytest

from test_native_range import launcher, run_vmd


def trajectory(path, gaps=False):
    xyz = np.zeros((11, 3), dtype="f4")
    xyz[:, 0] = np.arange(len(xyz))
    with h5py.File(path, "w") as hdf:
        hdf["types"] = np.array("A1 A1 A2 A2 B1 B1 B2 B2 B3 B4 NA".split(), dtype="S2")
        hdf["1"] = xyz
        if gaps:
            hdf["3"] = xyz + 1
            xyz[4:7] = np.nan
            hdf["2"] = xyz


EXPORT = """
    axes location off
    display projection Orthographic
    proc export_scene {tag} {
        display update ui
        render Tachyon $tag.dat
    }
"""


def colors(directory, name):
    scene = (directory / f"{name}.dat").read_text()
    colors = re.findall(r"Phong_size \S+ Color (\S+ \S+ \S+) TexFunc", scene)
    assert colors, name
    return np.asarray([line.split() for line in colors], dtype=float)


@pytest.mark.parametrize("mode", ["local", "stream"])
def test_tube_modes_preserve_camera_and_user_data(launcher, tmp_path, mode):
    path = tmp_path / "colors.cndb"
    trajectory(path)
    load = "mol new $env(SOURCE) waitfor all" if mode == "local" else "::cndb::open $env(SOURCE)"
    result = run_vmd(launcher, tmp_path, str(path), EXPORT + f"set m [{load}]\n" + """
        display update ui
        if {[lindex [molinfo $m get {{rep 0}}] 0 0] ne "CustomNewTube"} {error "No custom backbone"}
        export_scene smooth
        ::cndb::compartment $m A
        export_scene subset
        ::cndb::compartment $m All
        ::cndb::appearance $m -style Tube
        puts "LEGACY=[molinfo $m get {{rep 0} {color 0} {material 0}}]"
        proc snapshot {m s} {
            list [$s get {x y z type resid chain segid user beta occupancy radius}] [$s getbonds] \
                [molinfo $m get {center_matrix rotate_matrix scale_matrix global_matrix}] \
                [lmap name [colorinfo colors] {colorinfo rgb $name}] [colorinfo scale method]
        }
        set sites [atomselect $m all]
        set original [snapshot $m $sites]
        export_scene index
        mol addrep $m
        set r [expr {[molinfo $m get numreps] - 1}]
        set extra [mol repname $m $r]
        mol modselect $r $m {index 3}
        mol modstyle $r $m Points 7
        mol showrep $m $r off
        ::cndb::appearance $m -style Tube -color AB -material AOChalky -width 1.0
        ::cndb::paint $m A red
        ::cndb::compartment $m A
        export_scene active
        ::cndb::appearance $m -color Subtypes
        ::cndb::paint $m A1 orange
        ::cndb::paint $m A2 green
        ::cndb::compartment $m A
        export_scene subtypes
        foreach name {red orange green} {puts "$name=[colorinfo rgb $name]"}
        ::cndb::compartment $m All
        ::cndb::appearance $m -style Beads
        export_scene beads
        ::cndb::appearance $m -style Tube -color Index
        export_scene restored
        set r [mol repindex $m $extra]
        if {$r < 0 || [lindex [molinfo $m get [list [list selection $r]]] 0] ne "index 3" ||
            [lindex [molinfo $m get [list [list rep $r]]] 0 0] ne "Points"} {
            error "User representation changed"
        }
        if {[snapshot $m $sites] ne $original} {error "Changing color or style altered user data"}
        $sites delete
        mol delete $m
    """)
    smooth = (tmp_path / "smooth.dat").read_text()
    assert "VertexArray  Numverts" in smooth and "FCylinder" not in smooth
    assert "CustomNewTube" not in (tmp_path / "subset.dat").read_text()
    assert result["LEGACY"].startswith("{Tube ") and "Index AOChalky" in result["LEGACY"]
    index = colors(tmp_path, "index")
    assert len(np.unique(index, axis=0)) == 11
    np.testing.assert_allclose(colors(tmp_path, "restored"), index)
    for scene, names in [("active", ["red"]), ("subtypes", ["orange", "green"])]:
        actual = colors(tmp_path, scene)
        assert len(actual) == 4 * 6  # VMD emits six tube sections per selected site.
        for name in names:
            expected = np.fromstring(result[name], sep=" ")
            assert np.isclose(actual, expected, atol=1e-5).all(axis=1).sum() == len(actual) // len(names)
    assert (tmp_path / "beads.dat").read_text().count("\nSphere ") == 11


def check_broken_backbone(path, sites, bonds):
    scene = path.read_text()
    assert scene.count("\nSphere ") == sites
    segments = re.findall(r"FCylinder\s+Base (\S+) [^\n]*\s+Apex (\S+)", scene)
    assert len(segments) == 2 * bonds
    if bonds:
        # All fixture sites lie on the x axis. No half-bond can span the gap.
        x = np.asarray(segments, dtype=float)
        assert np.max(np.abs(x[:, 1] - x[:, 0])) < 0.1 * np.ptp(x)


def test_missing_sites_and_recovery(launcher, tmp_path):
    path = tmp_path / "gap.cndb"
    trajectory(path, gaps=True)
    run_vmd(launcher, tmp_path, str(path), EXPORT + """
        set m [::cndb::open $env(SOURCE)]
        ::cndb::appearance $m -style Tube
        foreach {pos style} {0 Tube 1 CPK 2 Tube 1 CPK 0 Tube} {
            ::cndb::frame $m $pos
            export_scene frame-$pos
            if {[lindex [molinfo $m get {{rep 0}}] 0 0] ne $style} {error "Expected $style at $pos"}
        }
    """)
    check_broken_backbone(tmp_path / "frame-1.dat", 8, 6)
    for pos in (0, 2):
        assert (tmp_path / f"frame-{pos}.dat").read_text().count("\nFCylinder") == 11 * 6


@pytest.mark.parametrize("sites,bonds", [(1, 0), (10, 8)])
def test_singleton_and_unbonded_chains(launcher, tmp_path, sites, bonds):
    path = tmp_path / "chains.ndb"
    path.write_text("".join(
        f"CHROM {i+1} A1 C{i//5} {i+1} {i+1000*(i//5)} 0 0 {i*100} {(i+1)*100} 0.0\n"
        for i in range(sites)
    ))
    run_vmd(launcher, tmp_path, str(path), EXPORT + """
        set m [mol new $env(SOURCE) waitfor all]
        display update ui
        export_scene chains
    """)
    check_broken_backbone(tmp_path / "chains.dat", sites, bonds)


def test_snapshot_rounds_bends_and_preserves_real_gaps(launcher, tmp_path):
    path = tmp_path / "hairpin.cndb"
    xyz = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [2, .25, 0],
                    [1, .25, 0], [0, .25, 0]], dtype="f4")
    with h5py.File(path, "w") as f:
        f["types"] = np.array(["A1"] * 3 + ["B1"] * 3, dtype="S2")
        f["1"] = xyz
        xyz[2:4] = np.nan
        f["2"] = xyz
    run_vmd(launcher, tmp_path, str(path), EXPORT + r"""
        set m [::cndb::open $env(SOURCE)]
        set sites [atomselect $m all]
        set coords [$sites get {x y z}]
        proc checkExport {tag} {
            ::cndb::rgb::exportScene $tag.dat
            file copy $tag.dat $tag.orig
            ::cndb::render::roundTubes $tag.dat
        }
        checkExport index
        ::cndb::appearance $m -material Transparent
        checkExport transparent
        ::cndb::appearance $m -material AOChalky
        set d [dict create levels {0 3 9 9 3 0} signals {0 3 9 9 3 0} chr chr1 label A nonzero 4]
        ::cndb::tracks::overlay $m $d
        set mark [graphics $m sphere {4 0 0} radius 0.1]
        checkExport track
        if {[$sites get {x y z}] ne $coords || ![graphics $m exists $mark]} {error "Scene changed"}
        ::cndb::compartment $m A
        checkExport filtered
        ::cndb::compartment $m All
        ::cndb::frame $m 1
        checkExport gap
        $sites delete
    """)
    for tag in ("index", "track"):
        old = (tmp_path / f"{tag}.orig").read_text()
        new = (tmp_path / f"{tag}.dat").read_text()
        assert "VertexArray" in old and "VertexArray" not in new
        prefix = old.split("VertexArray")[0]
        assert new.startswith(prefix)
        new = new[len(prefix):]
        centers = re.findall(r"Sphere\n  Center (.*)\n  Rad", new)
        segments = re.findall(r"FCylinder\n  Base (.*)\n  Apex (.*)\n", new)
        assert segments and segments == list(zip(centers, centers[1:]))
        radii = np.array(re.findall(r"  Rad (\S+)", new), dtype=float)
        assert len(radii) == len(segments) + len(centers)
        assert radii.min() > 0 and np.ptp(radii) == 0
        original_colors = set(old.split("\nColors\n")[1].split("\nTexture\n")[0].splitlines())
        assert original_colors == set(re.findall(r" Color (.*) TexFunc 0", new.split("End_Scene")[0]))
    for tag in ("gap", "filtered", "transparent"):
        assert (tmp_path / f"{tag}.orig").read_bytes() == (tmp_path / f"{tag}.dat").read_bytes()
