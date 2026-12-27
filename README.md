# CNDB and NDB reader for VMD 2

This repository proposes an update to the `cndb` reader bundled with
[VMD](https://www.ks.uiuc.edu/Research/vmd/). The 0.10 reader combines the
molfile reader and trajectory controls in one `cndbplugin.so`. Once VMD
ships the integrated build, users need no separate installation, startup
script or Python environment.

The `v0.10.0` tag follows approved updates to the 0.10 reader. Record the
commit SHA when building VMD so the same source can be retrieved later.

## View a chromosome

For local, single-trajectory CNDB or text NDB files, use **File → New Molecule**
as usual. The panel attaches to the molecule that VMD loads. Its frame controls
stay synchronized with the main window. **Detach** leaves all frames in VMD.

For streaming, click **CNDB** in the main menu bar or open **Plugins →
Visualization → CNDB Trajectory**. Choose **Examples** to try ENCODE or NDB,
browse for a file, or paste a direct CNDB URL and press Return. If there are
multiple trajectories, choose a replica and chromosome and click **Open**.
Use **Keep frame** before replacing a stream to keep its current frame.
When the active stream is the top molecule, VMD Main's play, reverse, pause,
step and endpoint commands control it. Use the CNDB slider for random access.
The main timeline counts the one frame held in memory.
Opening a multi-trajectory file through the standard molfile dialog can
produce a VMD read warning before the panel opens to ask for a selection.

**Source** accepts local files and direct CNDB URLs. For NDB, filter by study,
sample or filename, choose an entry and click **Fetch**. **Refresh** queries
the NDB visual viewer catalog. The bundled fallback contains 80 public links
from Foldpark’s NDB catalog and the NDB checkout. Opening them requires the
server to be reachable.

This development build detects legacy and indexed HDF5 files, CNDB 2.1
compact tables, 3.0 and 4.0 arrays, 4.0 Fast Start, 4.1 hybrid files and
native 5.0 and experimental 5.1 archives. Use the same file dialog or URL field for all of
them. No conversion, Python package or separate index is required.
The streaming panel shows the
declared version and index presence separately. In Tcl, use
`dict get [::cndb::stats $m] format_version` and
`dict get [::cndb::stats $m] indexed`. Files without a version marker
report `legacy`; local text files report `ndb`. The slider counts positions
from zero, while the displayed source IDs retain gaps and `t_` prefixes.

For [native CNDB 5](https://github.com/junioreif/OpenMiChroM/blob/cndb-5.1/docs/source/Reference/cndb_archive_layout.rst),
the first 32 KiB identify the trajectories. The reader requests the
selected descriptor page and irregular IDs only if needed, reads types
and genomic intervals, then fetches the requested frame directly. A jump
does not require decoding earlier frames. A 5.1 archive can mix adaptive
and unchanged 5.0 trajectories. Alignment and smoothing may
request additional frames. VMD displays float32 coordinates; use
OpenMiChroM for analysis at the file's original precision. Partial NaN
triplets and infinities cannot be displayed.

Public Dropbox file shares, Google Drive file links and OneDrive shares
are translated to download links when recognized. A direct HTTPS link
is preferable. The final host must return the original file bytes with
HTTP 206 and a matching Content-Range. Sign-in pages, download confirmation
screens and hosts that ignore Range cannot stream. In those cases download
the file explicitly and open the local copy.

Click **All ENCODE** from any tab to clear the model filter and browse all
56 physical models. In **Source → ENCODE**, search by sample,
sample and assembly (e.g. `A673_GRCh38`), file (`ENCFF837YND`) or ENCSR ID.
Select a match and click **Load model**, then choose a replica and chromosome
and click **Open**. Searching is offline. For the incomplete Calu3 deposit
(`ENCFF577IVZ`), the HTTP reader recognizes the exact archived object and
corrects two HDF5 offsets in memory. Only seven sampled trajectories are
listed (replica 2 for chr1 and replica 1 for chr2–7). The source is unchanged.
Each requested frame must still be readable. Missing groups are not inferred.

The **Style** menu groups the reader's geometry, width and material controls.
The default is **NewTube** with **AOChalky** material and **Index** coloring.
For a continuous chromosome the reader sets the CA backbone on that molecule
and uses VMD 2.0b1's CustomNewTube with a cubic B-spline. The smoothed
centerline can pass beside individual sites. Atom positions stay unchanged.
**Tube** retains the older cylinder rendering for index and type colors.
The reader fixes the width from the initial median bond spacing (one unit
if no bond is measurable). Seeking through a gap preserves that width.
If a chain breaks or sites
are missing, the reader switches to bond-following spheres to avoid false
connections. **Beads** provides a separate bead-and-bond view.

**Style → Smooth view (GLSL, whole scene)** is on by default for a fresh
CNDB scene when GLSL is available. It rounds the NewTube preview while
paused or rotating. Playback uses the lightweight backbone and restores
detail on pause. The shader affects the entire scene, so the reader leaves
mixed scenes and custom display modes alone. Uncheck the option to restore
the previous display mode and keep smoothing off for this VMD session.
Change the Index gradient in the panel or in VMD's Colors window. Both
update the preview and the exported colors. For full
skylight, shadows and antialiasing, use **Snapshot**.

Use **Color by** to switch between Index, A/B or individual subtypes. Click
the swatches to change compartment colors for this molecule. **Show**
filters sites independently of the color mode. **Fit** resets the camera.
In an otherwise empty VMD scene, the panel sets a white orthographic view
and uses the CET_R2 index gradient when the initial display uses the VMD
defaults. Changing the continuous color scale affects the entire VMD scene.

## Map an epigenomic track

Open K562 (`ENCFF026DPP`) and select **Tracks**. Choose an assay and a
file, then **Load track**. The embedded catalog matches the model on opening.
Only the selected track is fetched. Filter by target, ENCFF, ENCSR, `input`
or `related`. Input refers to a model input experiment. Related files share
the biosample term and assembly, but may differ in donor or treatment.
The Mello GM12878 500-frame series uses hg19. Keep the original filenames
for automatic matching of local copies. For unknown samples or assemblies,
supply your own matching track.

- ChIP-seq lists input peaks and related narrowPeak files.
- RNA-seq lists unique-read bigWig coverage by strand and biological replicate
  from input and related experiments. The reader uses full-resolution, compressed bedGraph
  sections and maps the maximum absolute coverage to each bead. This measures
  coverage, not gene-level expression.
- ATAC-seq lists replicated and IDR narrowPeak files with the same biosample
  ontology ID and assembly. Check the ENCSR experiment for donor, treatment
  and other conditions before interpreting an overlay.

To refresh the bundled snapshot, run
`python3 scripts/encode_catalog.py /path/to/encode-physical-models.json` and
`python3 scripts/encode_signals.py /path/to/encode-physical-models.json exports/*.json > data/encode-signals.tsv`
with ENCODE File search exports as described in the script. Then run
`python3 scripts/related_tracks.py /path/to/encode-physical-models.json related/*.json > data/related-tracks.tsv`
with the matching sample and assembly searches and rebuild.

**Local track** accepts plain or gzip files. **Auto** checks each filename
separately. Scored **BED** uses column 5, including BED7 through BED12.
**Peaks** uses column 7 for narrowPeak, broadPeak and recognized ENCODE
peak accessions. **bedGraph** uses column 4. Choose the format manually
before browsing if the suffix is ambiguous, for example a narrowPeak file
renamed to a generic `.bed`. The override applies once. Check the genome assembly
and chromosome before loading. A model must supply actual genomic intervals
for one chromosome. The reader maps zero-based, half-open BED intervals to
inclusive model intervals, independently of VMD's floating-point fields.

Each site receives the maximum positive overlapping signal. Hover over the
strip to inspect the strongest site in each column. The strip, molecule and
exports use the same sequential colors. Choose **Low** and **High** below
**Color by** to set the endpoints, including custom colors.

- **Rank** starts with NDB's white-to-green palette. Zero denotes no positive
  signal. Levels 1–9 rank positive sites within the track and chromosome,
  with ties sharing a rank. These ranks are relative to this sample.
- **Signal** maps the peak value linearly between **Min** and **Max**, like
  B-factor coloring. It uses 32 shades and preserves the original peak and
  genomic coordinates. Enter the limits and click **Apply** or press Return.
  Values outside the limits use the endpoint colors. **Auto** resets the
  range to 0–9 for Rank or zero to the largest positive peak for Signal.

Switch between **Track**, **A/B**, **Subtypes** and **Index** without
downloading again. **Clear track** restores the previous coloring.
Tracks use RGB graphics attached to that molecule. They never edit VMD's
shared color table, scalar ranges of other molecules, or atom fields.
NewTube uses one managed representation per chromosome. The older Tube
and Beads modes can use one selection per type and a separate bond representation.

## Edit a chromosome in VMD

In **VMD Main → Graphics**, select the chromosome's representation. Changing
**Material** or adjusting the default tube radius within the reader's width
range updates the smooth preview and its track colors. The underlying tube
can be hidden while the RGB curve is visible.

Choose another **Style**, **Color** or **Selection** to let VMD draw that
molecule directly. You can also click **VMD Reps…** in the trajectory panel.
The RGB overlay and CNDB filters give way to native controls. Playback,
alignment, smoothing and export remain available. For streamed data, include
`user > 0.5` in selections to exclude missing sites. Use CPK for discontinuous
selections because NewTube can join gaps.

**Return to CNDB** restores the preview and its cached track. Customized
native rows stay hidden until you select **VMD Reps…** again. Additional
representations you create in VMD remain independent.

## Export a figure or movie

**Snapshot → Save PNG** renders the entire visible VMD scene with bundled
Tachyon Full Shade. The defaults are 1000 × 1000 pixels, Auto Skylight 1.3
and 12 antialiasing samples. Enter a different size or quality directly
in the panel. The camera and VMD display dimensions stay unchanged.
For a complete, opaque NewTube backbone, the panel follows the center
of each ring in the exported VMD mesh and joins segments with round caps.
This prevents dark creases at sharp turns. The conversion affects only the
temporary Tachyon scene. It can increase ray tracing time. Transparent
materials, filtered selections and gaps retain the original geometry.
VMD's direct render command still exports the interactive geometry.

**Movie** shares these settings and defaults to the entire trajectory with
step 1. Adjust **First** and **Last** (zero-based, inclusive) and **Step**
as needed, then choose one of the three **Movie output** modes.

- **Tachyon .dat only** is the default. Click **Export .dat only…** to save
  one scene per selected frame for a cluster. This mode skips local rendering
  and video encoding. The folder contains only numbered `.dat` files.
- **Images only** renders one image per selected frame.
- **Images + .dat** renders each saved scene and keeps the matching image
  and scene together.

Both image modes offer Targa (`.tga`, the default), BMP, PPM and PNG.
With FFmpeg and H.264 support, select **Also MP4** to set **Movie FPS**
and encode the image sequence. **Snapshot** saves a single PNG.

Keep the view fixed during export. **Cancel** preserves completed files,
including a saved scene if its image is still rendering. The reader returns
to the original frame when export ends.

Positions 10, 20 and 30 become `frame-000000.dat`,
`frame-000001.dat` and `frame-000002.dat`. The first line of each file
records its original zero-based position. You can set FPS later when
assembling the rendered frames.

Copy the folder to the cluster and run Tachyon from that directory.
Each scene includes the camera, geometry, colors, resolution and antialiasing
settings. The second line gives the command for that frame, including the
Auto Skylight option. This example command produces a Targa image on the cluster.

```sh
tachyon frame-000000.dat -fullshade -auto_skylight 1.3 -aasamples 12 -res 1000 1000 -format TARGA -o frame-000000.tga
```

Each frame can render independently without VMD, the reader or the
original CNDB trajectory on the worker.

## Play and align a trajectory

The panel defaults to **Once**, forward, across the full trajectory.
Set the preview speed (1–120 FPS), inclusive **From** and **to** positions,
and **Once**, **Loop** or **Ping-pong**. **Reverse** changes direction.
The panel advances one frame at a time. Network or rendering delays can
lower the effective rate. Movie range, stride and output FPS are independent.

For multi-frame trajectories, the panel defaults to **Center of mass**.
Each frame is translated to match the center of **Ref** (zero-based, default
0). When the initial streamed frame is empty, the first nonempty frame
reached during viewing or export becomes the reference. The fit gives
equal weight to sites observed in both frames, independent of the display
filter. If the frames have no sites in common, **Center of mass** matches
the centers of their respective observed sites. Empty frames stay empty.

**RMSD** also rotates each frame to minimize distances between corresponding
sites. It requires at least three noncollinear sites in common and a unique
rotation. Standalone Tcl reads preserve the stored coordinates until
alignment is requested, for example with
`::cndb::alignment $m {Center of mass} 0`.

The reader fits the raw frames **before** averaging. In a resident trajectory
alignment temporarily updates VMD coordinates, keeping a byte-exact backup
(up to 256 MiB). Choose **Original** to restore them before editing or
measuring raw coordinates. The reader refuses to overwrite subsequent external
edits. For larger trajectories, use streaming. The source file stays unchanged.

**Smoothing** averages coordinates over the selected number of frames on
each side of the current frame. Enter 2 for a five-frame average or 0
(default) for no averaging. Play and export apply pending edits. Changing
the radius with the arrows keeps playback running. The setting follows
the chromosome through playback, snapshots and movies, including skipped
output frames. You can also use the trajectory smoothing control on a
reader-managed representation in VMD. The window repeats the first or last
frame at the ends, as VMD does. Use averaging only for time-ordered frames.

Smoothing alone leaves resident coordinates unchanged. In streaming mode
VMD holds one frame with the displayed coordinates. Choose **Original** and
a radius of 0 before measuring raw coordinates or using **Keep frame** for
an unmodified copy. Missing sites in the current
frame stay hidden. Missing neighbors are excluded from that site's average.
The reader caches up to 64 MiB of neighboring coordinates per stream. Large
windows can delay the first remote seek. The Tcl equivalent is
`::cndb::smooth $m 2` (0–100 frames per side).

During **Play** the panel reuses signal markers on a pale backbone. Their
cross-sectional area above the backbone increases with Rank or Signal
between the selected limits. The markers use a color from VMD's current
palette close to the high endpoint. Filtered and broken chains use individual sites.
**Pause** restores the precise RGB gradient. Native VMD playback of
resident frames returns to the full gradient after 350 ms of inactivity.
The snapshot and movie controls restore the full gradient before export.

This avoids repeated calls to the VMD 2.0b1 Tcl spheretube command, which
retains temporary arrays. Individual full-color redraws, including manual
seeks, can still increase memory use on that build. Movies use the same rounded
joins as snapshots for all visible, eligible NewTube chains. The other
chromosomes remain at their selected frames. The viewport can temporarily
show Index colors while the exported frames use the selected colors.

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

## License

Diego Barreto Gomes developed the original VMD CNDB reader. This reader
builds on work by Angel Mendieta and the vmd-michrom-cndb contributors.
HDF5 streaming follows Jim Robinson's hdf5-indexer convention. The C
implementation uses HDF5, Tcl, libcurl and zlib; the native CNDB 5
decoder follows the OpenMiChroM specification and does not use HDF5
to decode coordinates.

The reader is distributed under the [MIT License](LICENSE). VMD, its
dependencies and the example data retain their own terms.
