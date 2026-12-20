/* Map local ENCODE narrowPeak/BED and bedGraph data to CNDB sites using
 * the same overlap and rank convention as the NDB browser reader. */
#include <fcntl.h>
#include <strings.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

typedef struct {
  Tcl_WideInt start, end, prefix_end;
  int index;
} track_bin;

typedef enum { TRACK_BED, TRACK_PEAKS, TRACK_BEDGRAPH } track_format;

typedef struct {
  track_bin *bins;
  double *signals;
  const char *chromosome;
  int count, matched;
  track_format format;
  unsigned long long candidates;
} track_map;

static int track_bin_order(const void *a, const void *b) {
  const track_bin *x = a, *y = b;
  if (x->start != y->start) return x->start < y->start ? -1 : 1;
  return (x->end > y->end) - (x->end < y->end);
}

static int track_signal_order(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

static const char *track_chr(const char *name) {
  return strncasecmp(name, "chr", 3) ? name : name + 3;
}

static int track_position(const char *s, Tcl_WideInt *out) {
  if (!isdigit((unsigned char)*s)) return 0;
  char *end;
  errno = 0;
  long long n = strtoll(s, &end, 10);
  if (errno || *end) return 0;
  *out = n;
  return 1;
}

static int track_overlap(Tcl_Interp *interp, track_map *map, Tcl_WideInt start,
                         Tcl_WideInt end, double signal) {
  map->matched = 1;
  if (signal <= 0) return TCL_OK;

  /* First possible overlap in BED's zero-based, half-open coordinates.
   * The prefix maxima remain ordered even if intervals nest or repeat. */
  int lo = 0, hi = map->count;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (map->bins[mid].prefix_end <= start) lo = mid + 1;
    else hi = mid;
  }
  for (int i = lo; i < map->count && map->bins[i].start < end; i++) {
    if (++map->candidates > 100000000ULL)
      return tcl_error(interp, "Too many candidate track overlaps");
    int j = map->bins[i].index;
    if (map->bins[i].end > start && signal > map->signals[j]) map->signals[j] = signal;
  }
  return TCL_OK;
}

static int track_row(Tcl_Interp *interp, track_map *map, char *line, int row) {
  line += strspn(line, " \t");
  if (!*line || *line == '#') return TCL_OK;
  char *fields[7], *save = NULL;
  int n = 0;
  /* Preserve BED field numbers even when the optional name field is empty.
   * Also accept plain space-delimited bedGraph input. */
  if (strchr(line, '\t')) {
    while (n < 7) {
      fields[n++] = line;
      char *tab = strchr(line, '\t');
      if (!tab) break;
      *tab = '\0';
      line = tab + 1;
    }
  } else {
    for (char *s = strtok_r(line, " ", &save); s && n < 7; s = strtok_r(NULL, " ", &save))
      fields[n++] = s;
  }
  if (!n || !strcmp(fields[0], "track") || !strcmp(fields[0], "browser") ||
      !strncmp(fields[0], "track ", 6) || !strncmp(fields[0], "browser ", 8)) return TCL_OK;
  Tcl_WideInt start, end;
  if ((map->format == TRACK_BEDGRAPH ? n != 4 : n < 5) || !*track_chr(fields[0]) ||
      !track_position(fields[1], &start) || !track_position(fields[2], &end) ||
      start >= end) goto invalid;
  /* In standard BED7–12 field seven is thickStart, a genomic coordinate.
   * Only peak tracks use signalValue there. Keep the original score
   * fallback for shorter, scored peak rows from the ENCODE reader. */
  int column = map->format == TRACK_BEDGRAPH ? 3 :
               map->format == TRACK_PEAKS && n >= 7 ? 6 : 4;
  const char *value = fields[column];
  char *tail;
  errno = 0;
  double signal = strtod(value, &tail);
  if (errno || tail == value || !isfinite(signal)) goto invalid;
  while (*tail == ' ') tail++;
  if (*tail) goto invalid;
  if (strcasecmp(track_chr(fields[0]), map->chromosome)) return TCL_OK;
  return track_overlap(interp, map, start, end, signal);
invalid:
  Tcl_SetObjResult(interp, Tcl_ObjPrintf("Invalid %s data on line %d",
                                        map->format == TRACK_BEDGRAPH ? "bedGraph" :
                                        map->format == TRACK_PEAKS ? "BED peak" : "BED", row));
  return TCL_ERROR;
}

static int track_read(Tcl_Interp *interp, track_map *map, gzFile file) {
  char block[32768], line[65537];
  size_t used = 0;
  int row = 1;
  unsigned long long decoded = 0;
  for (;;) {
    int n = gzread(file, block, sizeof(block));
    if (n <= 0) {
      int code;
      gzerror(file, &code);
      if (n < 0 || code != Z_OK || !gzeof(file))
        return tcl_error(interp, "Truncated or corrupt track file");
      break;
    }
    decoded += n;
    if (decoded > 1024ULL * 1024 * 1024) return tcl_error(interp, "Decoded track exceeds 1 GiB");
    for (int i = 0; i < n; ++i) {
      unsigned char ch = (unsigned char)block[i];
      if (ch == '\n') {
        if (used && line[used - 1] == '\r') used--;
        line[used] = 0;
        if (track_row(interp, map, line, row++) != TCL_OK) return TCL_ERROR;
        if (row > 10000001) return tcl_error(interp, "Track exceeds ten million rows");
        used = 0;
      } else {
        if (used >= sizeof(line) - 1 || (ch < 32 && ch != '\t' && ch != '\r'))
          return tcl_error(interp, "Binary data or excessively long line in track file");
        line[used++] = (char)ch;
      }
    }
  }
  if (used && line[used - 1] == '\r') used--;
  line[used] = 0;
  return used ? track_row(interp, map, line, row) : TCL_OK;
}

static int track_result(Tcl_Interp *interp, const track_map *map) {
  double *sorted = malloc((size_t)map->count * sizeof(double));
  if (!sorted) return tcl_error(interp, "Cannot allocate track ranks");
  int count = 0;
  for (int i = 0; i < map->count; ++i)
    if (map->signals[i] > 0) sorted[count++] = map->signals[i];
  qsort(sorted, count, sizeof(double), track_signal_order);
  Tcl_Obj *levels = Tcl_NewListObj(0, NULL), *signals = Tcl_NewListObj(0, NULL);
  for (int i = 0; i < map->count; ++i) {
    double signal = map->signals[i];
    int lo = 0, hi = count;
    while (lo < hi) {
      int mid = lo + (hi - lo) / 2;
      if (sorted[mid] <= signal) lo = mid + 1;
      else hi = mid;
    }
    /* ceil(9 * upper_bound / number_positive), with ties sharing a color. */
    int level = signal > 0 ? (9 * lo + count - 1) / count : 0;
    Tcl_ListObjAppendElement(NULL, levels, Tcl_NewIntObj(level));
    Tcl_ListObjAppendElement(NULL, signals, Tcl_NewDoubleObj(signal));
  }
  free(sorted);
  Tcl_Obj *result = Tcl_NewDictObj();
  put_value(result, "levels", levels);
  put_value(result, "signals", signals);
  put_value(result, "nonzero", Tcl_NewIntObj(count));
  Tcl_SetObjResult(interp, result);
  return TCL_OK;
}

#include "cndb_bigwig.inc"

static int track_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  (void)data;
  if (objc != 5) {
    Tcl_WrongNumArgs(interp, 1, objv, "file chromosome genomicPositions bed|peaks|bedgraph|bigwig");
    return TCL_ERROR;
  }
  track_map map = {0};
  const char *format = Tcl_GetString(objv[4]);
  if (!strcmp(format, "bed")) map.format = TRACK_BED;
  else if (!strcmp(format, "peaks")) map.format = TRACK_PEAKS;
  else if (!strcmp(format, "bedgraph")) map.format = TRACK_BEDGRAPH;
  else if (strcmp(format, "bigwig"))
    return tcl_error(interp, "Choose bed, peaks, bedgraph or bigwig");
  map.chromosome = track_chr(Tcl_GetString(objv[2]));
  if (!*map.chromosome || strpbrk(map.chromosome, "\t\r\n "))
    return tcl_error(interp, "Invalid chromosome name");
  Tcl_Obj **positions;
  if (Tcl_ListObjGetElements(interp, objv[3], &map.count, &positions) != TCL_OK) return TCL_ERROR;
  if (map.count < 1 || map.count > 1000000)
    return tcl_error(interp, "Track mapping requires 1 to 1000000 genomic intervals");
  int status = TCL_ERROR;
  map.bins = malloc((size_t)map.count * sizeof(track_bin));
  map.signals = calloc((size_t)map.count, sizeof(double));
  if (!map.bins || !map.signals) {
    tcl_error(interp, "Cannot allocate genomic track");
    goto done;
  }
  for (int i = 0; i < map.count; ++i) {
    Tcl_Obj **pair;
    int n;
    Tcl_WideInt a, b;
    if (Tcl_ListObjGetElements(interp, positions[i], &n, &pair) != TCL_OK || n != 2 ||
        !track_position(Tcl_GetString(pair[0]), &a) ||
        !track_position(Tcl_GetString(pair[1]), &b) || (!a && !b)) {
      tcl_error(interp, "Expected nonnegative, inclusive CNDB genomic interval pairs");
      goto done;
    }
    if (b < a) { Tcl_WideInt swap = a; a = b; b = swap; }
    map.bins[i] = (track_bin){a ? a - 1 : 0, b, 0, i};
  }
  qsort(map.bins, map.count, sizeof(track_bin), track_bin_order);
  Tcl_WideInt max_end = 0;
  for (int i = 0; i < map.count; ++i) {
    if (map.bins[i].end > max_end) max_end = map.bins[i].end;
    map.bins[i].prefix_end = max_end;
  }

  const char *path = Tcl_GetString(objv[1]);
  if (!strcmp(format, "bigwig")) {
    status = bw_track(interp, &map, objv[1]);
    goto done;
  }
  int fd = open(path, O_RDONLY | O_NONBLOCK);
  struct stat st;
  if (fd < 0 || fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) ||
      st.st_size <= 0 || st.st_size > 250LL * 1024 * 1024) {
    if (fd >= 0) close(fd);
    tcl_error(interp, "Expected a nonempty local track file up to 250 MiB");
    goto done;
  }
  gzFile file = gzdopen(fd, "rb");
  if (!file) {
    close(fd);
    tcl_error(interp, "Could not open track file");
    goto done;
  }
  size_t len = strlen(path);
  if (len >= 3 && !strcasecmp(path + len - 3, ".gz") && gzdirect(file)) {
    tcl_error(interp, "Expected a gzip track");
  } else {
    status = track_read(interp, &map, file);
  }
  if (gzclose(file) != Z_OK) status = tcl_error(interp, "Truncated or corrupt track file");
  if (status == TCL_OK && !map.matched)
    status = tcl_error(interp, "No matching chromosome in track file");
  if (status == TCL_OK) status = track_result(interp, &map);
done:
  free(map.bins);
  free(map.signals);
  return status;
}
