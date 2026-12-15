"""Check the RGB colors VMD actually exports, including trajectory changes."""
import re

import h5py
import numpy as np

from test_native_range import launcher, run_vmd


GREEN = "ffffff e2f1e8 c5e3d2 a8d5bc 8bc7a6 6eb990 51ab7a 349d64 178f4e 00843d"


def make_scene(tmp_path):
    path = tmp_path / "chr1.cndb"
    with h5py.File(path, "w") as hdf:
        x = np.arange(10, dtype="f4")
        hdf["types"] = np.array(["A1", "B1"] * 5, dtype="S2")
        hdf["genomic_position"] = [[10*i + 1, 10*i + 10] for i in range(10)]
        hdf["1"] = np.column_stack((x, x*0, x*0))
        hdf["2"] = np.column_stack((x, x*0.1, x*0))
    (tmp_path / "track.bedgraph").write_text("".join(
        f"chr1\t{10*i}\t{10*i+10}\t{i*i}\n" for i in range(10)))
    return path


def colors(tmp_path, name):
    scene = (tmp_path / f"{name}.dat").read_text()
    rgb = re.findall(r"Phong_size \S+ Color (\S+ \S+ \S+) TexFunc", scene)
    return {tuple(np.rint(np.fromstring(row, sep=" ")*255).astype(int)) for row in rgb}


def test_track_tachyon_gradient_and_bounds(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        axes location off
        set m [::cndb::open $env(SOURCE)]
        set atoms [atomselect $m all]
        $atoms set user2 0.75
        set fields [$atoms get {beta occupancy user user2 type}]
        set data [::cndb::tracks::local $m track.bedgraph chr1 bedgraph]
        proc capture {tag} {
            display update
            display update ui
            render Tachyon $tag.dat
        }
        ::cndb::tracks::overlay $m $data
        capture green
        ::cndb::tracks::setRamp $m Rank 1 8 #f3f4f6 #174d9f
        capture custom
        ::cndb::tracks::setRamp $m Signal 4 36 #ffffff #0000ff
        ::cndb::frame $m 1
        capture raw
        if {[dict get $::cndb::tracks::active($m) signals] ne [dict get $data signals] ||
            [$atoms get {beta occupancy user user2 type}] ne $fields} {error "Mutation"}
        if {[molinfo $m get numframes] != 1} {error "Stream accumulated frames"}
        set good $::cndb::tracks::active($m)
        foreach pair {{0 0} {3 2} {-1 3} {0 Inf} {NaN 8} {bad 8} {0 10}} {
            if {![catch {::cndb::tracks::setRamp $m Rank {*}$pair #ffffff #222222}]} {
                error "Accepted invalid range $pair"
            }
        }
        if {$::cndb::tracks::active($m) ne $good} {error "Changed a valid mapping after error"}
        if {[::cndb::tracks::limits [dict create signals {0 0}] Signal] ne {0 1}} {
            error "Empty signal did not get a usable range"
        }
    """)
    assert colors(tmp_path, "green") == {tuple(bytes.fromhex(h)) for h in GREEN.split()}
    custom = colors(tmp_path, "custom")
    assert len(custom) == 8 and (243, 244, 246) in custom and (23, 77, 159) in custom
    # Signals i*i with cutoffs 4 and 36, including exact endpoints and clipping.
    assert colors(tmp_path, "raw") == {(255, 255, 255), (214, 214, 255), (156, 156, 255),
                                        (90, 90, 255), (0, 0, 255)}


def test_independent_tracks_never_write_vmd_colors(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        proc table {} {
            set result {}
            for {set i 0} {$i < [colorinfo max]} {incr i} {lappend result [colorinfo rgb $i]}
            return $result
        }
        set original [table]
        set a [::cndb::open $env(SOURCE)]
        set b [::cndb::open $env(SOURCE)]
        set other [mol new atoms 1500]
        animate dup $other
        if {![molinfo $other get numreps]} {mol addrep $other}
        mol modcolor 0 $other Index
        mol scaleminmax $other 0 0 820
        set limits [mol scaleminmax $other 0]
        set data [::cndb::tracks::local $a track.bedgraph chr1 bedgraph]
        ::cndb::tracks::overlay $a $data
        if {[table] ne $original} {error "A modified the global color table"}
        set left $::cndb::rgb::colors($a)
        set ids $::cndb::rgb::handles($a)
        ::cndb::tracks::overlay $b $data
        ::cndb::tracks::setRamp $b Signal 0 81 #eeeeee #ab120c
        if {[mol scaleminmax $other 0] ne $limits} {error "Changed user-defined limits"}
        if {[table] ne $original || $left ne $::cndb::rgb::colors($a) ||
            $ids ne $::cndb::rgb::handles($a) || $left eq $::cndb::rgb::colors($b)} {
            error "B changed another molecule's appearance"
        }
        if {[molinfo $a get numreps] != 1 || [molinfo $b get numreps] != 1} {error "Unexpected reps"}
        ::cndb::tracks::clear $a
        mol delete $b
        display update ui
        if {[table] ne $original} {error "VMD palette not restored"}
        color scale method CET_R2
        set fresh [table]
        color scale method RWB
        ::cndb::tracks::overlay $a $data
        color scale method CET_R2
        display update ui
        if {[table] ne $fresh || $::cndb::rgb::colors($a) ne $left} {error "Track lost after scale change"}
        ::cndb::tracks::clear $a
        if {[table] ne $fresh} {error "Stale colors after VMD scale change"}
    """)


def test_newtube_export_isolates_molecules_and_preserves_user_graphics(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        axes location off
        set a [::cndb::open $env(SOURCE)]
        set b [::cndb::open $env(SOURCE)]
        set mark [graphics $a sphere {5 2 0} radius 0.1]
        set data [::cndb::tracks::local $a track.bedgraph chr1 bedgraph]
        ::cndb::rgb::exportScene before.dat
        ::cndb::tracks::overlay $a $data
        ::cndb::rgb::exportScene after.dat
        ::cndb::tracks::overlay $b $data
        ::cndb::tracks::setRamp $b Signal 0 81 #eeeeee #ab120c
        ::cndb::rgb::exportScene both.dat
        if {[mol showrep $a 0] || [mol showrep $b 0]} {error "Hidden backbones left visible"}
        ::cndb::compartment $a A
        ::cndb::rgb::exportScene subset.dat
        ::cndb::tracks::clear $a
        if {[graphics $a list] ne $mark} {error "User graphics lost or leaked track graphics"}
    """)

    def mesh(name, mol):
        text = (tmp_path / f"{name}.dat").read_text()
        marker = f"# Mol[{mol}] Rep[0] CustomNewTube\n"
        return text.split(marker, 1)[1].split("End_VertexArray", 1)[0]

    assert mesh("before", 1) == mesh("after", 1)
    assert mesh("after", 0) == mesh("both", 0)
    assert mesh("before", 0).split("\nColors\n")[0] == mesh("after", 0).split("\nColors\n")[0]
    assert "# Mol[0] Rep[0] CustomNewTube" not in (tmp_path / "subset.dat").read_text()
    for mol, endpoint in [(0, "00843d"), (1, "ab120c")]:
        block = mesh("both", mol).split("\nColors\n")[1].split("\nTexture\n")[0]
        rgb = np.fromstring(block, sep=" ").reshape(-1, 3)
        assert rgb.shape == (12 * (14 * 10 + 1), 3)
        assert tuple(np.rint(rgb[-1] * 255).astype(int)) == tuple(bytes.fromhex(endpoint))
        if mol == 0:
            by_site = np.array([list(bytes.fromhex(h)) for h in GREEN.split()])
            expected = by_site.repeat(np.array([21] + [14] * 8 + [8]) * 12, axis=0)
            np.testing.assert_array_equal(np.rint(rgb * 255), expected)
