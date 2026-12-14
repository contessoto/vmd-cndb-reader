# GNU make. Build one VMD molfile plugin, including its Tcl controls.
# Linux: make VMD_INCLUDE=/path/to/plugins/include
# macOS: make HDF5_SRC=/path/to/hdf5-source HDF5_BUILD=/path/to/hdf5-build
PYTHON ?= python3
PKG_CONFIG ?= pkg-config
OUTPUT ?= build/native/cndbplugin.so
VMD_APP ?= /Applications/VMD2b1.app

.PHONY: all native linux macos
all: native
ifeq ($(shell uname -s),Darwin)
native: macos
else
native: linux
endif

# The macOS helper matches the bundled HDF5, Tcl, architecture and OS target.
# Use its --stage-app option directly to test in a separate application.
macos:
	@test -n "$(HDF5_SRC)" && test -n "$(HDF5_BUILD)" || \
		{ echo 'Set HDF5_SRC and HDF5_BUILD to the matching HDF5 source and configured build directories.' >&2; exit 2; }
	"$(PYTHON)" scripts/build_native.py --vmd-app "$(VMD_APP)" \
		--hdf5-source "$(HDF5_SRC)" --hdf5-build "$(HDF5_BUILD)" --output "$(OUTPUT)"

# Use VMD's own headers and library versions. Override the flags below when
# building with a custom toolchain. Link only the Tcl 8.6 stub archive.
CFLAGS ?= -O2 -Wall -Wextra -Wno-unused-parameter
HDF5_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags hdf5)
HDF5_LIBS ?= $(shell $(PKG_CONFIG) --libs hdf5)
TCL_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags tcl)
TCL_STUB_LIBS ?= $(shell $(PKG_CONFIG) --libs-only-L tcl) -ltclstub8.6
HTTP_CFLAGS ?= $(shell $(PKG_CONFIG) --cflags libcurl zlib)
HTTP_LIBS ?= $(shell $(PKG_CONFIG) --libs libcurl zlib)
SHARED_FLAGS ?= -shared -Wl,-z,defs

linux:
	@test -f "$(VMD_INCLUDE)/molfile_plugin.h" && test -f "$(VMD_INCLUDE)/vmdplugin.h" || \
		{ echo 'Set VMD_INCLUDE to the directory containing molfile_plugin.h and vmdplugin.h.' >&2; exit 2; }
	mkdir -p build/native "$$(dirname "$(OUTPUT)")"
	PYTHONUTF8=1 "$(PYTHON)" -B -c 'import sys; from pathlib import Path; sys.path.insert(0, "scripts"); from build_native import embed_controls; embed_controls(Path("build/native"))'
	$(CC) $(CPPFLAGS) $(CFLAGS) -std=gnu11 -fPIC -D_FILE_OFFSET_BITS=64 \
		-DUSE_TCL_STUBS -DVMDCNDB_STREAM=1 -I"$(VMD_INCLUDE)" -Ibuild/native \
		$(HDF5_CFLAGS) $(TCL_CFLAGS) $(HTTP_CFLAGS) \
		cndbplugin.c cndb_http.c cndb_index.c $(LDFLAGS) $(SHARED_FLAGS) \
		$(TCL_STUB_LIBS) $(HDF5_LIBS) $(HTTP_LIBS) -lm $(LDLIBS) -o "$(OUTPUT)"
