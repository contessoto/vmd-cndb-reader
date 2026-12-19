/* ENCODE RNA coverage: little-endian bigWig v4, single-leaf chromosome
 * dictionary, zlib-compressed bedGraph sections. Read full resolution data,
 * never the approximate zoom levels. Reject unsupported encodings. */
typedef unsigned char bw_byte;
typedef struct {
  void *file;
  track_map *map;
  Tcl_Interp *interp;
  uint32_t chr;
  uint64_t index, window, end, previous;
  unsigned nodes, blocks;
  bw_byte *buffer, *plain;
} bw_reader;

static uint32_t bw16(const bw_byte *p) { return p[0] | (p[1] << 8); }
static uint32_t bw32(const bw_byte *p) { return bw16(p) | (bw16(p+2) << 16); }
static uint64_t bw64(const bw_byte *p) { return bw32(p) | ((uint64_t)bw32(p+4) << 32); }

#define BW_WINDOW (1024u * 1024u)
static int bw_block(bw_reader *r, uint64_t off, uint64_t n) {
  if (++r->blocks > 20000 || !n || n > BW_WINDOW || off < r->previous ||
      off >= r->index || n > r->index-off) return -1;
  r->previous = off+n;
  if (off < r->window || off+n > r->end) {
    size_t len = r->index-off < BW_WINDOW ? (size_t)(r->index-off) : BW_WINDOW;
    if (cndb_signal_read(r->file, off, len, r->buffer)) return -1;
    r->window = off;
    r->end = off+len;
  }
  uLongf bytes = BW_WINDOW;
  bw_byte *p = r->plain;
  if (uncompress(p, &bytes, r->buffer+(off-r->window), (uLong)n) != Z_OK ||
      bytes < 24 || p[20] != 1 || bw32(p) != r->chr ||
      bytes != 24 + 12*bw16(p+22)) return -1;
  for (size_t i = 24; i < bytes; i += 12) {
    uint32_t start = bw32(p+i), end = bw32(p+i+4), bits = bw32(p+i+8);
    float value;
    memcpy(&value, &bits, sizeof(value));
    if (start >= end || !isfinite(value)) return -1;
    /* Minus strand files can encode coverage as a negative value. */
    if (track_overlap(r->interp, r->map, start, end, fabs(value)) != TCL_OK) return -1;
  }
  return 0;
}

static int bw_node(bw_reader *r, uint64_t off, int depth) {
  bw_byte head[4];
  if (depth > 8 || ++r->nodes > 2048 || off < r->index ||
      cndb_signal_read(r->file, off, 4, head) || head[0] > 1) return -1;
  unsigned count = bw16(head+2), width = head[0] ? 32 : 24;
  if (!count || count > 4096) return -1;
  bw_byte *items = malloc(count*width);
  if (!items) return -1;
  int rc = cndb_signal_read(r->file, off+4, count*width, items);
  for (unsigned i = 0; !rc && i < count; i++) {
    bw_byte *p = items + i*width;
    if (bw32(p) > r->chr || bw32(p+8) < r->chr) continue;
    uint64_t child = bw64(p+16);
    rc = head[0] ? bw_block(r, child, bw64(p+24)) : bw_node(r, child, depth+1);
  }
  free(items);
  return rc;
}

static int bw_chromosome(bw_reader *r) {
  bw_byte h[64];
  if (cndb_signal_read(r->file, 0, 64, h) || bw32(h) != 0x888ffc26u ||
      bw16(h+4) != 4 || !bw32(h+52) || bw32(h+52) > BW_WINDOW) return -1;
  uint64_t dict = bw64(h+8);
  r->index = bw64(h+24);
  if (cndb_signal_read(r->file, dict, 36, h) || bw32(h) != 0x78ca8c91u ||
      bw32(h+12) != 8 || h[32] != 1 || bw64(h+16) != bw16(h+34)) return -1;
  unsigned key = bw32(h+8), count = bw16(h+34);
  if (!key || key > 128 || count > 4096) return -1;
  for (unsigned i = 0; i < count; i++) {
    bw_byte entry[136];
    if (cndb_signal_read(r->file, dict+36+i*(key+8), key+8, entry)) return -1;
    r->chr = bw32(entry+key);
    entry[key] = 0;
    if (strcasecmp(track_chr((char *)entry), r->map->chromosome)) continue;
    if (cndb_signal_read(r->file, r->index, 48, h) || bw32(h) != 0x2468ace0u) return -1;
    return bw_node(r, r->index+48, 0);
  }
  return -1;
}

static int bw_track(Tcl_Interp *interp, track_map *map, Tcl_Obj *obj) {
  Tcl_Obj **pair;
  Tcl_WideInt size;
  int n, len;
  if (Tcl_ListObjGetElements(interp, obj, &n, &pair) != TCL_OK || n != 2 ||
      Tcl_GetWideIntFromObj(interp, pair[1], &size) != TCL_OK || size < 64 || size > 2147483648LL)
    return tcl_error(interp, "Expected ENCODE bigWig URL and size");
  const char *url = Tcl_GetStringFromObj(pair[0], &len);
  if (len > 128 || memchr(url, 0, len) || Tcl_RegExpMatch(interp, url,
      "^https://encode-public[.]s3[.]amazonaws[.]com/[0-9]{4}/[0-9]{2}/[0-9]{2}/"
      "[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}/ENCFF[0-9]{3}[A-Z]{3}[.]bigWig$") != 1)
    return tcl_error(interp, "Expected a public ENCODE bigWig URL");
  bw_reader r = {.map=map, .interp=interp, .file=cndb_signal_open(url, size)};
  if (!r.file) return tcl_error(interp, "Cannot open ENCODE bigWig or verify its size");
  r.buffer = malloc(BW_WINDOW);
  r.plain = malloc(BW_WINDOW);
  int ok = r.buffer && r.plain && !bw_chromosome(&r) && map->matched;
  free(r.buffer);
  free(r.plain);
  cndb_signal_close(r.file);
  if (!ok) return tcl_error(interp, "Cannot read ENCODE bigWig for this chromosome");
  return track_result(interp, map);
}
