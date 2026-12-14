# CNDB and NDB reader for VMD 2

This repository proposes an update to the `cndb` reader bundled with
[VMD](https://www.ks.uiuc.edu/Research/vmd/). Version 0.5 combines the
molfile reader and trajectory controls in one `cndbplugin.so`. Once VMD
ships the integrated build, users need no separate installation, startup
script or Python environment.

## View a chromosome

1. Open **Extensions → Visualization → CNDB Trajectory**. Browse for a local
   CNDB or text NDB file, or paste a direct CNDB URL from NDB or ENCODE.
2. Click **Inspect**, select a replica and chromosome when available, then
   click **Open**.
3. Use **All**, **A**, **B** or **Other** to change the visible compartments.
   Move the slider or press **Play** to replace the single frame held in VMD.
4. Choose **Keep snapshot** before opening a second trajectory to leave the
   first molecule on screen.

Try [ENCODE file ENCFF161DID](https://www.encodeproject.org/files/ENCFF161DID/)
in the panel using the URL below, or run this example in the VMD Tk Console
or text mode.

```tcl
set url https://encode-public.s3.amazonaws.com/2023/02/02/7f75d816-342a-4b49-adbd-aaa499dc5201/ENCFF161DID.cndb
puts [::cndb::inspect $url]
set m [::cndb::open $url -trajectory replica1_chr1]
::cndb::frame $m 4999
::cndb::compartment $m A
::cndb::compartment $m All
puts [::cndb::stats $m]
::cndb::close $m
```

Frame positions start at zero. `::cndb::frame` returns the original source
key. Closing the stream keeps the current snapshot visible.

For conventional multi-frame loading, use `mol new trajectory.cndb waitfor all`
or `mol new structure.ndb waitfor all`. If the CNDB contains multiple groups,
set `env(VMDCNDB_TRAJECTORY)` to a name returned by `::cndb::inspect` first.

## Integrate into a VMD build

These steps are for [VMD plugin maintainers](https://gitlab.com/tcbgUIUC/vmd-plugins).
Both targets use GNU Make and Python 3 to embed the Tcl sources and produce
`build/native/cndbplugin.so`.

**Linux** requires a C compiler, the target VMD plugin headers, HDF5, Tcl 8.6
headers and stubs, libcurl and zlib. The [Makefile](Makefile) obtains library
flags from `pkg-config` by default.

```sh
make linux VMD_INCLUDE="$VMD_SOURCE/plugins/include"
```

**macOS** targets the VMD 2.0b1 Apple Silicon bundle. Supply the app and the
HDF5 source and configured build directories matching its bundled library.

```sh
make macos VMD_APP="$VMD_APP" HDF5_SRC="$HDF5_SRC" HDF5_BUILD="$HDF5_BUILD"
```

Replace the existing `plugins/<arch>/molfile/cndbplugin.so` in the distribution.
After molfile discovery, include this block once in `scripts/vmd/loadplugins.tcl`
to initialize the embedded commands, colors and panel.

```tcl
# CNDB bundled controls (the same library registers the molfile reader).
if {[catch {
    load [file join $env(VMDDIR) plugins [vmdinfo arch] molfile cndbplugin.so] Cndb
} cndbInitError]} {
    puts stderr "CNDB controls unavailable: $cndbInitError"
}
unset -nocomplain cndbInitError
```

To stage both changes in a fresh macOS development copy, run the
[build helper](scripts/build_native.py) with an unused destination.

```sh
python3 scripts/build_native.py --vmd-app "$VMD_APP" \
  --hdf5-source "$HDF5_SRC" --hdf5-build "$HDF5_BUILD" \
  --stage-app "$PWD/build/VMD-CNDB.app"
```

## Run the integration tests

On a macOS desktop with the staged VMD build, use Python with pytest, h5py,
NumPy and Pillow. The tests launch VMD in a clean profile and exercise the
reader, a local HTTP Range server, rendered bead colors and the GUI. Omit
`VMD_CNDB_TEST_GUI=1` to skip the GUI test.

```sh
VMD_CNDB_TEST_APP="$PWD/build/VMD-CNDB.app" VMD_CNDB_TEST_GUI=1 python3 -m pytest -q tests
```

## Data and limitations

- CNDB supports root-level frames and grouped trajectories. Text NDB is
  local only. Remote CNDB requires HTTP byte ranges with valid 206 responses.
  Inspection and uncached seeks are synchronous and can be slow without a
  usable embedded index. Regenerate the index after editing a trajectory,
  since unchanged frame counts can hide stale entries.
- Coordinates retain their stored units by default. Compartment labels are
  in `type`. Genomic interval starts and ends map to `beta` and `occupancy`.
  A includes A, A1 and A2. B includes B and B1 through B4. Other includes
  unassigned sites. Filters change only the reader's representations. They
  preserve user-added representations, coordinates and the camera.
- Use the trajectory controls for missing observations. They hide sites
  with three NaN coordinates and break the backbone at gaps. Select
  `user > 0.5` when measuring or exporting a streamed frame or its snapshot
  to exclude placeholders. Standard multi-frame loading requires finite
  coordinates.

## Credits and license

Diego Enry Barreto Gomes developed VMD's original CNDB reader. This work builds
on [vmd-michrom-cndb](https://github.com/angmr7/vmd-michrom-cndb/tree/b90fbb905b0e573bc90b0700810cae6e8b0e749d) by Angel
Mendieta and contributors, with compatibility and streaming work by Vinicius
Contessoto and the Center for Theoretical Biological Physics (CTBP).
The reader is distributed under the [MIT License](LICENSE). VMD, its
dependencies and the example data retain their own terms.
