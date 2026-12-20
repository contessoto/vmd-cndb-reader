"""Build and optionally stage VMD 2.0b1's bundled CNDB reader on Apple Silicon.

The compiler uses HDF5 headers at build time. The reader uses the HDF5
library supplied in the VMD application at runtime.
"""
import argparse
import base64
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import zlib

ROOT = Path(__file__).resolve().parents[1]
VMD_DIR = Path("Contents/vmd2b1")
READER = VMD_DIR / "plugins/MACOSXARM64/molfile/cndbplugin.so"
STARTUP = VMD_DIR / "scripts/vmd/loadplugins.tcl"
LOAD_READER = """
# CNDB bundled controls (the same library registers the molfile reader).
if {[catch {
    load [file join $env(VMDDIR) plugins [vmdinfo arch] molfile cndbplugin.so] Cndb
} cndbInitError]} {
    puts stderr "CNDB controls unavailable: $cndbInitError"
}
unset -nocomplain cndbInitError
"""


def mac_target(binary):
    arch = subprocess.check_output(["lipo", "-archs", str(binary)], text=True).strip()
    build = subprocess.check_output(["vtool", "-show-build", str(binary)], text=True)
    minos = re.search(r"^\s*minos\s+([0-9.]+)$", build, re.MULTILINE)
    if arch != "arm64" or not minos or not re.search(r"^\s*platform\s+MACOS$", build, re.MULTILINE):
        raise ValueError(f"Expected a macOS arm64 binary with a deployment target: {binary}")
    return arch, minos.group(1)


def check_linkage(reader, hdf5):
    listing = subprocess.check_output(["otool", "-L", str(reader)], text=True)
    dependencies = {line.strip().split(" (compatibility version ", 1)[0]
                    for line in listing.splitlines()[1:]}
    expected = {f"@executable_path/../Frameworks/{hdf5.name}", "/usr/lib/libSystem.B.dylib",
                "/usr/lib/libcurl.4.dylib", "/usr/lib/libz.1.dylib"}
    if dependencies != expected:
        raise ValueError(f"Unexpected reader dependencies:\n{listing}")
    print(listing.rstrip())


def install_reader(binary, app):
    destination = app / READER
    startup = app / STARTUP
    original = startup.read_text()
    # A fresh inode also avoids stale code-signature cache entries when updating a loaded reader.
    with tempfile.TemporaryDirectory(dir=destination.parent, prefix=".cndb-") as temp:
        incoming = Path(temp) / destination.name
        shutil.copy2(binary, incoming)
        if LOAD_READER in original:
            os.replace(incoming, destination)
            return
        with tempfile.TemporaryDirectory(dir=startup.parent, prefix=".cndb-") as scripts:
            updated = Path(scripts) / startup.name
            shutil.copy2(startup, updated)
            updated.write_text(original + LOAD_READER)
            backup = Path(temp) / "previous.so"
            shutil.copy2(destination, backup)
            os.replace(incoming, destination)
            try:
                os.replace(updated, startup)
            except BaseException:
                os.replace(backup, destination)
                raise


def embed_controls(directory):
    scripts = ["cndb_native.tcl", "cndb_alignment.tcl", "cndb_smoothing.tcl", "cndb_colors.tcl", "cndb_reps.tcl", "cndb_display.tcl",
               "cndb_round.tcl", "cndb_render.tcl", "cndb_movie.tcl", "cndb_gradient.tcl", "cndb_tracks.tcl", "cndb_rgb.tcl",
               "cndb_catalog.tcl", "cndb_tools.tcl", "cndb_panel.tcl"]
    source = "\n".join((ROOT / "tcl" / name).read_text() for name in scripts)
    catalog = (ROOT / "data" / "encode-tracks.tsv").read_bytes()
    catalog += (ROOT / "data" / "encode-signals.tsv").read_bytes()
    catalog += (ROOT / "data" / "related-tracks.tsv").read_bytes()
    catalog += b"".join(b"N\t" + line for line in (ROOT / "data" / "ndb-files.txt").read_bytes().splitlines(True))
    encoded = base64.encodebytes(zlib.compress(catalog, 9)).decode("ascii")
    source += "\nset ::cndb::tracks::catalog [encoding convertfrom utf-8 " \
              "[zlib decompress [binary decode base64 {\n" + encoded + "}]]]\n"
    # Tcl_EvalEx accepts UTF-8. Split into C literals at line boundaries.
    literals = [json.dumps(line, ensure_ascii=False) for line in source.splitlines(keepends=True)]
    (directory / "cndb_controls.h").write_text(
        "static const char cndb_controls[] =\n" + "\n".join(literals) + ";\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vmd-app", type=Path, default=Path("/Applications/VMD2b1.app"))
    parser.add_argument("--hdf5-source", type=Path, required=True)
    parser.add_argument("--hdf5-build", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=ROOT / "build/native/cndbplugin.so")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--stage-app", type=Path, help="Create a fresh development copy of VMD")
    modes.add_argument("--install", action="store_true", help="Replace cndbplugin.so in --vmd-app")
    args = parser.parse_args()
    app = args.vmd_app.resolve()
    source = args.hdf5_source.resolve()
    configured = args.hdf5_build.resolve()
    include = app / VMD_DIR / "plugins/include"
    core = app / VMD_DIR / "vmd_MACOSXARM64"
    tcl = app / "Contents/Frameworks/Tcl.framework/Versions/8.6"
    libraries = list((app / "Contents/Frameworks").glob("libhdf5.*.dylib"))
    if len(libraries) != 1:
        parser.error("Expected exactly one bundled HDF5 library")
    hdf5 = libraries[0]
    for path in [core, app / READER, app / STARTUP, tcl / "Headers/tcl.h", tcl / "libtclstub8.6.a",
                 source / "src/hdf5.h", configured / "src/H5pubconf.h",
                 include / "molfile_plugin.h"]:
        if not path.is_file():
            parser.error(f"Missing build input: {path}")

    output = args.output.resolve()
    if app == output or app in output.parents:
        parser.error("--output must be outside --vmd-app; use --install to update its reader")
    stage = args.stage_app.absolute() if args.stage_app else None
    if stage:
        if stage.is_symlink() or stage.exists():
            parser.error("--stage-app must not already exist")
        stage = stage.resolve()
        if app in stage.parents or stage == output or stage in output.parents:
            parser.error("--stage-app must be outside --vmd-app and separate from --output")

    arch, minos = mac_target(core)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".cndb-build-") as temp:
        binary = Path(temp) / READER.name
        embed_controls(Path(temp))
        command = [os.environ.get("CC", "clang"), "-O2", "-g", "-fPIC", "-Wall", "-Wextra",
                   "-Wno-unused-parameter", "-bundle", "-arch", arch, f"-mmacosx-version-min={minos}",
                   f"-I{include}", f"-I{source / 'src'}", f"-I{source / 'src/H5FDsubfiling'}",
                   f"-I{configured / 'src'}", f"-I{temp}", f"-I{tcl / 'Headers'}",
                   "-DUSE_TCL_STUBS", "-DVMDCNDB_STREAM=1", str(ROOT / "cndbplugin.c"),
                   str(ROOT / "cndb_http.c"), str(ROOT / "cndb_index.c"),
                   str(tcl / "libtclstub8.6.a"), str(hdf5), "-lcurl", "-lz", "-o", str(binary)]
        subprocess.run(command, check=True)
        if mac_target(binary) != (arch, minos):
            parser.error(f"Compiled reader does not match VMD's target ({arch}, macOS {minos})")
        check_linkage(binary, hdf5)
        if stage:
            stage.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=stage.parent, prefix=".vmd-stage-") as staging:
                staged_app = Path(staging) / stage.name
                subprocess.run(["ditto", str(app), str(staged_app)], check=True)
                install_reader(binary, staged_app)
                staged_app.rename(stage)
        elif args.install:
            install_reader(binary, app)
        os.replace(binary, output)
    print(f"Built {output} for {arch}, macOS {minos}")
    if stage or args.install:
        print(f"Native cndb reader installed: {(stage or app) / READER}")


if __name__ == "__main__":
    main()
