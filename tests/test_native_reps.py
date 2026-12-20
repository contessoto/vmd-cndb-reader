"""Exercise edits from VMD's own representation commands in the bundled reader."""
import h5py
import numpy as np

from test_native_gradient import GREEN, colors, make_scene
from test_native_range import launcher, run_vmd


def test_material_and_radius_follow_index_track_and_playback(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        axes location off
        set m [::cndb::open $env(SOURCE)]
        set other [::cndb::open $env(SOURCE)]
        set ::cndb::panel::smoothView 1
        ::cndb::draw $m
        ::cndb::draw $other
        mol off $other
        proc checkMaterial {m ids material} {
            if {[::cndb::reps::isNative $m] ||
                [dict get [::cndb::appearance $m] material] ne $material ||
                [graphics $m info [lindex $ids 0]] ne "material [lsearch -exact [material list] $material]"} {
                error "Mismatched material $material"
            }
        }
        set ids $::cndb::rgb::handles($m)
        mol modmaterial 0 $m Glossy
        update
        checkMaterial $m $ids Glossy
        checkMaterial $other $::cndb::rgb::handles($other) AOChalky
        ::cndb::tracks::overlay $m [::cndb::tracks::local $m track.bedgraph chr1 bedgraph]
        set rgb $::cndb::rgb::colors($m)
        mol modstyle 0 $m CustomNewTube 0.675 12 1 1
        mol modmaterial 0 $m Opaque
        if {abs([dict get [::cndb::appearance $m] width]-1.5) > 0.0001} {error "Tube radius"}
        checkMaterial $m $ids Opaque
        ::cndb::rgb::paint $m motion
        set moving $::cndb::rgb::moving($m)
        mol modmaterial 0 $m Glossy
        update
        checkMaterial $m $moving Glossy
        if {$moving ne $::cndb::rgb::moving($m)} {error "Reallocated markers"}
        ::cndb::rgb::restoreStill $m
        ::cndb::frame $m 1
        checkMaterial $m $::cndb::rgb::handles($m) Glossy
        if {$rgb ne $::cndb::rgb::colors($m) || [mol showrep $m 0]} {error "Lost track"}
        display update
        render Tachyon track.dat
        ::cndb::rgb::exportScene mesh.dat
        checkMaterial $m $::cndb::rgb::handles($m) Glossy
    """)
    assert colors(tmp_path, "track") == {tuple(bytes.fromhex(h)) for h in GREEN.split()}


def test_native_edits_survive_stream_export_and_switches(launcher, tmp_path):
    path = make_scene(tmp_path)
    run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        ::cndb::tracks::overlay $m [::cndb::tracks::local $m track.bedgraph chr1 bedgraph]
        set marker [graphics $m sphere {5 5 5} radius 0.1]
        mol addrep $m
        mol modstyle 1 $m Points 7
        mol modmaterial 1 $m Transparent
        update
        if {[::cndb::reps::isNative $m]} {error "Unrelated rep"}
        set extra [molinfo $m get {{rep 1} {material 1}}]
        ::cndb::rgb::paint $m motion
        mol modcolor 0 $m ColorID 1
        mol modstyle 0 $m VDW 0.5 20
        mol modselect 0 $m {index 0 to 5}
        # Export before idle. The reader must not repaint the original tube.
        ::cndb::rgb::exportScene vdw.dat
        set fields {{rep 0} {selection 0} {color 0}}
        set chosen [molinfo $m get $fields]
        if {![::cndb::reps::isNative $m] || ![mol showrep $m 0] ||
            [graphics $m list] ne $marker || [dict size [::cndb::render::tubeTargets]] ||
            $chosen ne {{VDW 0.5 20} {index 0 to 5} {ColorID 1}}} {error "VMD takeover $chosen"}
        foreach pos {1 0 1 0} {
            ::cndb::frame $m $pos
            ::cndb::reps::resume $m
            ::cndb::draw $m
            if {[molinfo $m get numreps] != 3 || [mol showrep $m 0] ||
                ![info exists ::cndb::rgb::handles($m)]} {error "Reader restore"}
            ::cndb::reps::activate $m
            if {[molinfo $m get numreps] != 2 || ![mol showrep $m 0] ||
                [molinfo $m get $fields] ne $chosen || [graphics $m list] ne $marker ||
                [molinfo $m get {{rep 1} {material 1}}] ne $extra} {error "Lost native edits"}
        }
        ::cndb::reps::resume $m
        ::cndb::draw $m
        mol modcolor 0 $m ColorID 4
        update
        if {![mol showrep $m 0] || [molinfo $m get numreps] != 2 ||
            [molinfo $m get {{color 0}}] ne {{ColorID 4}}} {error "Parked edit"}
    """)


def test_managed_visibility_deletion_and_missing_sites(launcher, tmp_path):
    path = make_scene(tmp_path)
    with h5py.File(path, "a") as hdf:
        hdf["2"][3, :] = np.nan
    run_vmd(launcher, tmp_path, str(path), """
        set m [::cndb::open $env(SOURCE)]
        ::cndb::appearance $m -color AB
        ::cndb::compartment $m A
        ::cndb::reps::activate $m
        if {[lindex [molinfo $m get {{rep 0}}] 0 0] ne "CPK"} {error "Joining gaps"}
        mol showrep $m 0 off
        ::cndb::frame $m 1
        if {[mol showrep $m 0]} {error "Rep re-enabled"}
        mol modstyle 0 $m Points 3
        mol showrep $m 0 on
        ::cndb::frame $m 0
        if {[lindex [molinfo $m get {{rep 0}}] 0 0] ne "Points"} {error "Rep overwritten"}
        ::cndb::reps::resume $m
        ::cndb::draw $m
        mol delrep 1 $m
        ::cndb::frame $m 1
        if {[molinfo $m get numreps] != 1 || [llength [graphics $m list]] ||
            ![::cndb::reps::isNative $m]} {error "Resurrected deleted rep"}
        mol modmaterial 0 $m Glossy
        mol delete $m
        display update ui
        update
        if {[info exists ::cndb::reps::pending($m)] || [::cndb::reps::isNative $m]} {
            error "Deleted molecule retained state"
        }
    """)
