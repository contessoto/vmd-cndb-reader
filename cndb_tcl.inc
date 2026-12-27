/* Tcl entry point exported by the same shared library as VMD's molfile reader.
 * Tcl owns the lifetime of every session. HDF5 calls run on VMD's Tcl thread. */
#include <tcl.h>
#include "cndb_http.h"
#include "cndb_index.h"
#include "cndb_controls.h"

typedef struct {
  char *source;
  hid_t file;
  cndb_catalog *catalog;
  binary_source *binary;
  format_t format;
  Tcl_Obj *names;
  int remote, text, refs, has_root;
} source_t;

typedef struct {
  source_t *last;
  unsigned long serial;
  Tcl_Interp *gui;
  char *pending_path;
} interpreter_t;

/* Only a molfile open on the GUI's own thread may raise the selector.
 * The file callback must return before running any Tcl or opening a second
 * reader. A text-mode load still requires an explicit group name. */
static _Thread_local interpreter_t *panel_state;

static void show_trajectory_choice(ClientData data) {
  interpreter_t *state = data;
  Tcl_Interp *interp = state->gui;
  Tcl_Obj *args[] = {Tcl_NewStringObj("::cndb::panel::chooseTrajectory", -1),
                    Tcl_NewStringObj(state->pending_path, -1)};
  free(state->pending_path);
  state->pending_path = NULL;
  Tcl_Preserve(interp);
  Tcl_InterpState saved = Tcl_SaveInterpState(interp, TCL_OK);
  Tcl_IncrRefCount(args[0]);
  Tcl_IncrRefCount(args[1]);
  if (Tcl_EvalObjv(interp, 2, args, TCL_EVAL_GLOBAL) != TCL_OK)
    fprintf(stderr, "cndb: cannot open trajectory selector: %s\n", Tcl_GetStringResult(interp));
  Tcl_DecrRefCount(args[1]);
  Tcl_DecrRefCount(args[0]);
  Tcl_RestoreInterpState(interp, saved);
  Tcl_Release(interp);
}

static void queue_trajectory_choice(const char *path) {
  if (!panel_state) return;
  char *copy = strdup(path);
  if (!copy) return;
  if (!panel_state->pending_path)
    Tcl_DoWhenIdle(show_trajectory_choice, panel_state);
  free(panel_state->pending_path);
  panel_state->pending_path = copy;
}

typedef struct {
  handle_t *reader;
  source_t *source;
  float *coords;
  /* Consecutive windows reuse every frame except the new leading edge. */
  float *window, *reference;
  int mode, refpos;
  int slots, cached[201];
} session_t;

static int tcl_error(Tcl_Interp *interp, const char *message) {
  Tcl_SetObjResult(interp, Tcl_NewStringObj(message, -1));
  return TCL_ERROR;
}

static void source_release(source_t *src) {
  if (!src || --src->refs) return;
  if (src->file >= 0) H5Fclose(src->file);
  if (src->catalog) cndb_catalog_free(src->catalog);
  binary_release(src->binary);
  Tcl_DecrRefCount(src->names);
  free(src->source);
  free(src);
}

static void release_interpreter(ClientData data, Tcl_Interp *interp) {
  interpreter_t *state = data;
  if (panel_state == state) panel_state = NULL;
  if (state->pending_path) {
    Tcl_CancelIdleCall(show_trajectory_choice, state);
    free(state->pending_path);
  }
  source_release(state->last);
  free(state);
}

static int append_name(const char *name, void *data) {
  return Tcl_ListObjAppendElement(NULL, data, Tcl_NewStringObj(name, -1)) == TCL_OK ? 0 : -1;
}

static int append_key(const char *key, void *data) {
  return add_frame(data, key, 0);
}

static herr_t inspect_link(hid_t parent, const char *key, const H5L_info_t *info, void *data) {
  source_t *src = data;
  if (src->format.packed) {
    hid_t group = H5Gopen2(parent, key, H5P_DEFAULT);
    if (group < 0) return 0;
    int present = packed_group(group);
    H5Gclose(group);
    return present ? append_name(key, src->names) : 0;
  }
  if (!src->has_root && digits(frame_number(key))) {
    hid_t frame = H5Dopen2(parent, key, H5P_DEFAULT);
    if (frame >= 0) {
      H5Dclose(frame);
      src->has_root = 1;
      return append_name("/", src->names);
    }
  }
  hid_t group = H5Gopen2(parent, key, H5P_DEFAULT);
  if (group < 0) return 0;
  hid_t spatial = H5Gopen2(group, "spatial_position", H5P_DEFAULT);
  H5Gclose(group);
  if (spatial < 0) return 0;
  H5Gclose(spatial);
  return append_name(key, src->names);
}

static source_t *open_source(Tcl_Interp *interp, const char *path) {
  source_t *src = calloc(1, sizeof(*src));
  if (!src) return NULL;
  src->refs = 1;
  src->file = -1;
  src->names = Tcl_NewListObj(0, NULL);
  Tcl_IncrRefCount(src->names);
  src->source = strdup(path);
  if (!src->source) goto fail;
  src->remote = !strncmp(path, "https://", 8) || !strncmp(path, "http://", 7);
  void *raw = NULL;
  if (src->remote) src->file = cndb_http_open(path, &raw);
  if (!src->remote || raw) {
    int native = binary_probe(path, raw, &src->binary);
    if (native < 0) {
      tcl_error(interp, "Cannot open file or invalid CNDB 5 directory.");
      goto fail;
    }
    if (native) {
      if (binary_names(src->binary, append_name, src->names)) goto fail;
      return src;
    }
  }
  if (src->remote) {
    if (src->file < 0) {
      tcl_error(interp, "Unable to open remote CNDB. Check HTTPS and HTTP 206 byte-range support.");
      goto fail;
    }
  } else if (H5Fis_hdf5(path) > 0) {
    src->file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (src->file < 0) goto fail;
  } else {
    FILE *in = fopen(path, "r");
    if (!in) {
      tcl_error(interp, "Cannot open local file");
      goto fail;
    }
    fclose(in);
    src->text = 1;
    append_name("/", src->names);
    return src;
  }
  if (read_format(src->file, &src->format, path, src->remote) < 0) {
    tcl_error(interp, "Unsupported or malformed CNDB version.");
    goto fail;
  }
  if (src->format.packed && packed_group(src->file) && append_name("/", src->names)) goto fail;
  if (src->remote) src->catalog = legacy_catalog(src->file, &src->format);
  if (src->format.root_table) {
    /* CNDB 2.1 root-only trajectories advertise their frame table here.
     * Walking their HDF5 group could touch metadata beside every frame. */
    if (append_name("/", src->names)) goto fail;
  } else if (src->remote && cndb_calu_recovery(src->file)) {
    /* Other links include incomplete groups. These seven have been checked
     * independently for topology, time axis and first/interior/last frames. */
    for (int chr = 1; chr <= 7; chr++) {
      char group[32];
      snprintf(group, sizeof(group), "replica%d_chr%d", chr == 1 ? 2 : 1, chr);
      if (append_name(group, src->names)) goto fail;
    }
  } else if (src->catalog) {
    if (cndb_catalog_names(src->catalog, append_name, src->names) < 0) goto fail;
  } else if (H5Literate(src->file, H5_INDEX_NAME, H5_ITER_NATIVE, NULL, inspect_link, src) < 0) {
    tcl_error(interp, "Cannot read the HDF5 directory. Check for an incomplete file or a failed range request.");
    goto fail;
  }
  int count;
  if (Tcl_ListObjLength(interp, src->names, &count) != TCL_OK || !count) {
    tcl_error(interp, "No chromosome trajectory found");
    goto fail;
  }
  return src;
fail:
  source_release(src);
  return NULL;
}

static void release_session(ClientData data) {
  session_t *session = data;
  close_reader(session->reader);
  source_release(session->source);
  free(session->coords);
  free(session->window);
  free(session->reference);
  free(session);
}

static void put_value(Tcl_Obj *dict, const char *name, Tcl_Obj *value) {
  Tcl_DictObjPut(NULL, dict, Tcl_NewStringObj(name, -1), value);
}

#include "cndb_tracks.inc"
#include "cndb_curve.inc"
#include "cndb_alignment.inc"
#include "cndb_peaks_fetch.inc"

static Tcl_Obj *structure_dict(handle_t *h) {
  Tcl_Obj *result = Tcl_NewDictObj();
  Tcl_Obj *rows = Tcl_NewListObj(0, NULL);
  Tcl_Obj *genomic = Tcl_NewListObj(0, NULL);
  int exact = h->intervals != NULL || h->sites != NULL;
  /* Keep the list aligned with the atom indices or return an empty list.
   * Text NDB can have placeholder genomic offsets in otherwise valid rows. */
  for (int i = 0; h->sites && i < h->n; i++) {
    const ndb_site_t *site = h->sites + i;
    if (site->start < 0 || site->end < 0 || (!site->start && !site->end)) {
      exact = 0;
      break;
    }
  }
  for (int i = 0; i < h->n; i++) {
    molfile_atom_t *a = h->atoms + i;
    Tcl_Obj *values[] = {Tcl_NewStringObj(a->type, -1), Tcl_NewIntObj(a->resid),
                         Tcl_NewStringObj(a->chain, -1), Tcl_NewStringObj(a->segid, -1),
                         Tcl_NewDoubleObj(a->bfactor),
                         Tcl_NewDoubleObj(h->has_genomic_positions ? a->occupancy : 1)};
    Tcl_ListObjAppendElement(NULL, rows, Tcl_NewListObj(6, values));
    if (exact) {
      Tcl_WideInt start = h->sites ? h->sites[i].start : (Tcl_WideInt)h->intervals[i][0];
      Tcl_WideInt end = h->sites ? h->sites[i].end : (Tcl_WideInt)h->intervals[i][1];
      Tcl_Obj *pair[] = {Tcl_NewWideIntObj(start), Tcl_NewWideIntObj(end)};
      Tcl_ListObjAppendElement(NULL, genomic, Tcl_NewListObj(2, pair));
    }
  }
  put_value(result, "sites", rows);
  put_value(result, "genomic", genomic);
  put_value(result, "total", Tcl_NewIntObj(h->n));
  put_value(result, "frames", Tcl_NewIntObj(h->nf));
  put_value(result, "format_version", Tcl_NewStringObj(h->format.version, -1));
  put_value(result, "indexed", Tcl_NewBooleanObj(h->format.indexed));
  return result;
}

static Tcl_Obj *transfer_stats(session_t *session) {
  Tcl_Obj *result = Tcl_NewDictObj();
  unsigned long long requests = 0, bytes = 0, size = 0;
  if (session->source->remote && session->source->binary)
    cndb_raw_stats(session->source->binary->remote, &requests, &bytes, &size);
  else if (session->source->remote)
    cndb_http_stats(session->reader->file, &requests, &bytes, &size);
  put_value(result, "requests", Tcl_NewWideIntObj(requests));
  put_value(result, "bytes", Tcl_NewWideIntObj(bytes));
  put_value(result, "size", Tcl_NewWideIntObj(size));
  return result;
}

static int read_scaled(Tcl_Interp *interp, handle_t *h, int pos, float *coords) {
  int rc;
  H5E_BEGIN_TRY {
    rc = h->text ? text_frame(h, h->frames[pos].offset, coords, 0) : load_coordinates(h, pos, coords);
  } H5E_END_TRY;
  if (rc < 0) return tcl_error(interp, "Cannot read frame or its topology changed");
  for (int i = 0; i < h->n; i++) {
    float *xyz = coords + (size_t)i * 3;
    if (isnan(xyz[0]) && isnan(xyz[1]) && isnan(xyz[2])) continue;
    for (int k = 0; k < 3; k++) {
      xyz[k] = (float)(xyz[k] * h->scale);
      if (!isfinite(xyz[k]))
        return tcl_error(interp, "Partial or invalid site. Only complete NaN triplets denote missing sites.");
    }
  }
  return TCL_OK;
}

/* Cache fitted frames, never an average of frames in different poses. */
static int set_alignment(Tcl_Interp *interp, session_t *s, int mode, int refpos) {
  if (s->mode == mode && s->refpos == refpos) return TCL_OK;
  if (refpos < 0 || refpos >= s->reader->nf)
    return tcl_error(interp, "Reference frame out of range");
  float *ref = NULL;
  if (mode != ALIGN_RAW) {
    size_t size = (size_t)s->reader->n * 3;
    ref = malloc(size * sizeof(float));
    if (!ref) return tcl_error(interp, "Cannot allocate reference frame");
    if (read_scaled(interp, s->reader, refpos, ref) != TCL_OK) {
      free(ref);
      return TCL_ERROR;
    }
    size_t i = 0;
    while (i < size && isnan(ref[i])) i += 3;
    if (i == size) {
      free(ref);
      return tcl_error(interp, "Empty reference. Choose a frame with observed sites.");
    }
  }
  free(s->reference);
  s->reference = ref;
  s->refpos = refpos;
  s->mode = mode;
  for (int i = 0; i < s->slots; i++) s->cached[i] = -1;
  return TCL_OK;
}

static int read_pose(Tcl_Interp *interp, session_t *s, int pos, float *xyz) {
  if (read_scaled(interp, s->reader, pos, xyz) != TCL_OK) return TCL_ERROR;
  if (s->mode == ALIGN_RAW) return TCL_OK;
  return align_xyz(interp, s->mode, xyz, s->reference, (size_t)s->reader->n * 3);
}

/* Match VMD smoothrep: a symmetric window with the endpoint repeated
 * outside the trajectory. Never substitute the placeholder centroid for
 * missing data or resurrect an unobserved site in the displayed frame. */
static int window_coordinates(Tcl_Interp *interp, session_t *s, int pos, int radius) {
  handle_t *h = s->reader;
  int slots = radius ? 2 * radius + 1 : 0;
  if (slots > h->nf) slots = h->nf;
  size_t stride = (size_t)h->n * 3;
  if (slots != s->slots) {
    if (slots && stride > (64u * 1024 * 1024) / sizeof(float) / slots)
      return tcl_error(interp, "Smoothing exceeds 64 MiB. Choose fewer neighboring frames.");
    free(s->window);
    s->slots = 0;
    s->window = slots ? malloc(stride * slots * sizeof(float)) : NULL;
    if (slots && !s->window) return tcl_error(interp, "Cannot allocate smoothing window");
    s->slots = slots;
    for (int i = 0; i < slots; i++) s->cached[i] = -1;
  }
  if (!slots) return read_pose(interp, s, pos, s->coords);

  int first = pos > radius ? pos - radius : 0;
  int last = radius < h->nf - pos ? pos + radius : h->nf - 1;
  const float *frames[201];
  int weights[201];
  for (int j = first; j <= last; j++) {
    int slot = j % slots;
    float *xyz = s->window + stride * slot;
    if (s->cached[slot] != j) {
      s->cached[slot] = -1;
      if (read_pose(interp, s, j, xyz) != TCL_OK) return TCL_ERROR;
      s->cached[slot] = j;
    }
    frames[j-first] = xyz;
    weights[j-first] = 1 + (j == 0 ? radius - pos : 0)
                         + (j == h->nf-1 ? radius - (j-pos) : 0);
  }
  for (size_t i = 0; i < stride; i += 3) {
    if (isnan(frames[pos-first][i])) {
      for (int k = 0; k < 3; k++) s->coords[i+k] = NAN;
      continue;
    }
    double sum[3] = {0};
    int count = 0;
    for (int j = 0; j <= last-first; j++) {
      if (isnan(frames[j][i])) continue;
      count += weights[j];
      for (int k = 0; k < 3; k++) sum[k] += (double)frames[j][i+k] * weights[j];
    }
    for (int k = 0; k < 3; k++) s->coords[i+k] = (float)(sum[k] / count);
  }
  return TCL_OK;
}

static int stream_position(Tcl_Interp *interp, session_t *session, int pos, int radius) {
  handle_t *h = session->reader;
  if (pos < 0 || pos >= h->nf) return tcl_error(interp, "Frame position out of range");
  if (window_coordinates(interp, session, pos, radius) != TCL_OK) return TCL_ERROR;
  float *coords = session->coords;
  char label[32];
  int count = 0;
  double center[3] = {0, 0, 0};
  for (int i = 0; i < h->n; i++) {
    float *xyz = coords + (size_t)i * 3;
    if (isnan(xyz[0])) continue;
    for (int k = 0; k < 3; k++) center[k] += xyz[k];
    count++;
  }
  if (count) {
    for (int k = 0; k < 3; k++) center[k] /= count;
  }

  /* A VMD molecule has a fixed atom count. Hidden slots at the observed
   * centroid (origin for a fully empty frame) keep display bounds finite.
   * The user mask is authoritative, including when no sites are visible. */
  Tcl_Obj *rows = Tcl_NewListObj(0, NULL);
  Tcl_Obj *adjacency = Tcl_NewListObj(0, NULL);
  int bond = 0;
  for (int i = 0; i < h->n; i++) {
    float *xyz = coords + (size_t)i * 3;
    int visible = isfinite(xyz[0]);
    Tcl_Obj *row[4];
    for (int k = 0; k < 3; k++) row[k] = Tcl_NewDoubleObj(visible ? xyz[k] : center[k]);
    row[3] = Tcl_NewIntObj(visible);
    Tcl_ListObjAppendElement(NULL, rows, Tcl_NewListObj(4, row));

    Tcl_Obj *partners = Tcl_NewListObj(0, NULL);
    while (bond < h->nb && h->to[bond] < i + 1) bond++;
    for (int j = bond; j < h->nb && h->from[j] <= i + 1; j++) {
      int other = (h->to[j] == i + 1 ? h->from[j] : h->to[j]) - 1;
      if (visible && isfinite(coords[(size_t)other * 3]))
        Tcl_ListObjAppendElement(NULL, partners, Tcl_NewIntObj(other));
    }
    Tcl_ListObjAppendElement(NULL, adjacency, partners);
  }
  Tcl_Obj *result = Tcl_NewDictObj();
  put_value(result, "values", rows);
  put_value(result, "bonds", adjacency);
  put_value(result, "observed", Tcl_NewIntObj(count));
  put_value(result, "position", Tcl_NewIntObj(pos));
  put_value(result, "frame_id", Tcl_NewStringObj(frame_key(h, pos, label), -1));
  Tcl_SetObjResult(interp, result);
  return TCL_OK;
}

static int session_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  session_t *session = data;
  if (objc < 2) return tcl_error(interp, "Expected structure, frame, stats or close");
  const char *op = Tcl_GetString(objv[1]);
  if (!strcmp(op, "frame") && (objc == 3 || objc == 4 || objc == 6)) {
    /* Tcl's integer conversion accepts octal and can wrap large negative
     * values into valid positions. Match the panel's decimal input rules. */
    int length, pos = 0;
    const char *s = Tcl_GetStringFromObj(objv[2], &length);
    if (!length) return tcl_error(interp, "Expected a decimal frame position");
    for (int i = 0; i < length; i++) {
      int digit = s[i] - '0';
      if (digit < 0 || digit > 9) return tcl_error(interp, "Expected a decimal frame position");
      if (pos > (INT_MAX - digit) / 10) return tcl_error(interp, "Frame position out of range");
      pos = 10 * pos + digit;
    }
    int radius = 0;
    if (objc >= 4 && (Tcl_GetIntFromObj(interp, objv[3], &radius) != TCL_OK ||
                       radius < 0 || radius > 100))
      return tcl_error(interp, "Expected a smoothing radius from 0 to 100");
    int mode = ALIGN_RAW, refpos = 0;
    if (objc == 6 && (alignment_mode(interp, objv[4], &mode) != TCL_OK ||
                      Tcl_GetIntFromObj(interp, objv[5], &refpos) != TCL_OK)) return TCL_ERROR;
    if (set_alignment(interp, session, mode, refpos) != TCL_OK) return TCL_ERROR;
    return stream_position(interp, session, pos, radius);
  }
  if (objc != 2) return tcl_error(interp, "Unexpected command arguments");
  if (!strcmp(op, "structure")) Tcl_SetObjResult(interp, structure_dict(session->reader));
  else if (!strcmp(op, "stats")) Tcl_SetObjResult(interp, transfer_stats(session));
  else if (!strcmp(op, "close")) Tcl_DeleteCommand(interp, Tcl_GetString(objv[0]));
  else return tcl_error(interp, "Unknown reader operation");
  return TCL_OK;
}

static int open_stream_groups(handle_t *h, const char *name, cndb_catalog *catalog) {
  if (open_groups(h, name) < 0) return -1;
  if (cndb_calu_recovery(h->file)) {
    hid_t time = H5Dopen2(h->group, "time", H5P_DEFAULT);
    if (time < 0) return -1;
    hsize_t dims[1];
    int valid = !shape(time, 1, dims) && dims[0] == 9999;
    H5Dclose(time);
    if (!valid || H5Lexists(h->spatial, "9999", H5P_DEFAULT) <= 0) return -1;
    for (int i = 1; i <= 9999; i++) {
      char key[16];
      snprintf(key, sizeof(key), "%d", i);
      if (add_frame(h, key, 0)) return -1;
    }
  } else if (catalog && cndb_catalog_matches(catalog, name, h->group, h->spatial)) {
    if (cndb_catalog_frames(catalog, name, append_key, h) < 0 || !h->nf) return -1;
    qsort(h->frames, (size_t)h->nf, sizeof(frame_t), order);
    /* An index with duplicate JSON keys can pass a link-count check while
     * omitting a frame. Discard it and enumerate HDF5 using the same buffer. */
    for (int i = 1; i < h->nf; i++) {
      if (strcmp(h->frames[i - 1].key, h->frames[i].key)) continue;
      while (h->nf) free(h->frames[--h->nf].key);
      break;
    }
  }
  /* If the index predates a trajectory update, HDF5 provides the current keys. */
  return read_hdf_structure(h);
}

static int start_session(Tcl_Interp *interp, interpreter_t *state, source_t *src, const char *name) {
  int n;
  Tcl_ListObjLength(interp, src->names, &n);
  if (!*name && n == 1) {
    Tcl_Obj *only;
    Tcl_ListObjIndex(interp, src->names, 0, &only);
    name = Tcl_GetString(only);
  }
  if (!*name) return tcl_error(interp, "Select a trajectory with -trajectory from ::cndb::inspect");
  int match = 0;
  for (int i = 0; i < n; i++) {
    Tcl_Obj *item;
    Tcl_ListObjIndex(interp, src->names, i, &item);
    if (!strcmp(name, Tcl_GetString(item))) { match = 1; break; }
  }
  if (!match) return tcl_error(interp, "Unknown trajectory. Select a name returned by ::cndb::inspect.");
  session_t *session = calloc(1, sizeof(*session));
  if (!session) return tcl_error(interp, "Unable to allocate session");
  handle_t *h = session->reader = new_reader();
  session->source = src;
  src->refs++;
  if (!h) goto fail;
  if (src->binary) {
    if (binary_select(h, src->binary, name)) goto fail;
  } else if (src->text) {
    if (open_text(h, src->source) < 0) goto fail;
  } else {
    h->file = H5Freopen(src->file);
    h->format = src->format;
    if (h->file < 0 || open_stream_groups(h, name, src->catalog) < 0) goto fail;
  }
  if (bonds(h) < 0) goto fail;
  session->coords = calloc((size_t)h->n, 3 * sizeof(float));
  if (!session->coords) goto fail;
  char cmd[80];
  snprintf(cmd, sizeof(cmd), "::cndb::_session%lu", ++state->serial);
  Tcl_CreateObjCommand(interp, cmd, session_cmd, session, release_session);
  Tcl_SetObjResult(interp, Tcl_NewStringObj(cmd, -1));
  return TCL_OK;
fail:
  release_session(session);
  return tcl_error(interp, "Unable to open trajectory. Check its layout, types and source availability.");
}

static int source_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  interpreter_t *state = data;
  if (objc == 3 && !strcmp(Tcl_GetString(objv[1]), "download_url")) {
    char *url = cndb_download_url(Tcl_GetString(objv[2]));
    if (!url) return tcl_error(interp, "Invalid file sharing URL");
    Tcl_SetObjResult(interp, Tcl_NewStringObj(url, -1));
    free(url);
    return TCL_OK;
  }
  if (objc == 2 && !strcmp(Tcl_GetString(objv[1]), "release")) {
    source_release(state->last);
    state->last = NULL;
    return TCL_OK;
  }
  if (objc < 3 || objc > 4) return tcl_error(interp, "Expected inspect path or open path trajectory");
  const char *path = Tcl_GetString(objv[2]);
  int inspect = !strcmp(Tcl_GetString(objv[1]), "inspect");
  int result = TCL_ERROR;
  H5E_BEGIN_TRY {
    source_t *src = state->last;
    /* An explicit inspection refreshes even an unchanged URL. Existing
     * sessions retain their own reference to the previous file version. */
    if (inspect || !src || strcmp(src->source, path)) {
      source_release(src);
      state->last = src = open_source(interp, path);
    }
    if (src && inspect) {
      Tcl_SetObjResult(interp, src->names);
      result = TCL_OK;
    } else if (src && !strcmp(Tcl_GetString(objv[1]), "open")) {
      result = start_session(interp, state, src, objc == 4 ? Tcl_GetString(objv[3]) : "");
    }
  } H5E_END_TRY;
  if (result == TCL_ERROR && !*Tcl_GetStringResult(interp))
    return tcl_error(interp, "Unable to inspect CNDB metadata");
  return result;
}

VMDPLUGIN_API int Cndb_Init(Tcl_Interp *interp) {
  if (!Tcl_InitStubs(interp, "8.6", 0)) return TCL_ERROR;
  if (Tcl_Eval(interp, "namespace eval ::cndb {}") != TCL_OK) return TCL_ERROR;
  interpreter_t *state = calloc(1, sizeof(*state));
  if (!state) return TCL_ERROR;
  Tcl_SetAssocData(interp, "cndb.stream", release_interpreter, state);
  Tcl_CreateObjCommand(interp, "::cndb::_source", source_cmd, state, NULL);
  Tcl_CreateObjCommand(interp, "::cndb::_track", track_cmd, NULL, NULL);
  Tcl_CreateObjCommand(interp, "::cndb::_align", align_cmd, NULL, NULL);
  Tcl_CreateObjCommand(interp, "::cndb::_curve", curve_cmd, NULL, NULL);
  Tcl_CreateObjCommand(interp, "::cndb::_ndbcatalog", peakdata_cmd, state, NULL);
  Tcl_CreateObjCommand(interp, "::cndb::_peakdata", peakdata_cmd, NULL, NULL);
  if (Tcl_EvalEx(interp, cndb_controls, -1, TCL_EVAL_GLOBAL) != TCL_OK)
    return TCL_ERROR;
  if (Tcl_GetVar(interp, "tk_version", TCL_GLOBAL_ONLY)) {
    state->gui = interp;
    panel_state = state;
  }
  return Tcl_PkgProvide(interp, "cndb_native", "0.10");
}
