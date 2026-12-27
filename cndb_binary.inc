/* Native CNDB 5.x: share the exact same immutable source between inspection
 * and playback. See OpenMiChroM/docs/source/Reference/cndb_archive_layout.rst.
 * The binary reader never invokes HDF5 to parse the file, nor executes JSON. */
#include "cndb_json.inc"
#include <zlib.h>

#define B5_HEAD 32768u
#define B5_CATALOG (2u * 1024 * 1024)
#define B5_PAGE (64u * 1024 * 1024)
#define B5_TILE 1600u

typedef struct {
  unsigned long long size;
  unsigned refs;
  void *remote;
  FILE *local;
  j5_doc directory;
  unsigned names, pages;
  int version;
} binary_source;

typedef struct {
  uint64_t base;
  uint32_t *slots, stride;
  int first, end;
} binary_segment;

typedef struct binary_track {
  binary_source *src;
  uint64_t first, step;
  unsigned char *ids;
  char prefix[3];
  unsigned bytes, big, width, tiles, parts;
  int adaptive;
  binary_segment segments[64];
} binary_track;

static uint64_t b5_word(const unsigned char *src, unsigned n, int big) {
  uint64_t v = 0;
  for (unsigned i = 0; i < n; i++) v |= (uint64_t)src[big ? n-i-1 : i] << (8*i);
  return v;
}

static uint32_t b5_u32(const unsigned char *src) {
  return (uint32_t)b5_word(src, 4, 0);
}

static double b5_real(uint64_t bits, unsigned width) {
  if (width == 4) {
    uint32_t x = (uint32_t)bits;
    float value;
    memcpy(&value, &x, sizeof(value));
    return value;
  }
  double value;
  memcpy(&value, &bits, sizeof(value));
  return value;
}

static void binary_release(binary_source *src) {
  if (!src || --src->refs) return;
  if (src->local) fclose(src->local);
  cndb_raw_close(src->remote);
  j5_free(&src->directory);
  free(src);
}

static void binary_close(binary_track *t) {
  if (!t) return;
  free(t->ids);
  for (unsigned i = 0; i < t->parts; i++) free(t->segments[i].slots);
  binary_release(t->src);
  free(t);
}

static int b5_read(binary_source *src, uint64_t offset, size_t length, void *dest) {
  if (!length || offset > src->size || length > src->size - offset) return -1;
  if (src->remote) return cndb_raw_read(src->remote, offset, length, dest);
#ifdef _WIN32
  if (_fseeki64(src->local, offset, SEEK_SET)) return -1;
#else
  if (fseeko(src->local, (off_t)offset, SEEK_SET)) return -1;
#endif
  return fread(dest, 1, length, src->local) == length ? 0 : -1;
}

/* Require exactly one complete zlib member, no suffix or truncated input.
 * Grow only as needed for JSON; one sentinel byte detects overruns. */
static unsigned char *b5_inflate(const unsigned char *in, size_t n, size_t limit, size_t *used) {
  z_stream z = {0};
  if (!n || n > B5_PAGE || !limit || limit > 80000000 || inflateInit(&z) != Z_OK) return NULL;
  z.next_in = (Bytef *)in;
  z.avail_in = (uInt)n;
  unsigned char *buf = NULL;
  size_t cap = 0;
  int ok = 0;
  for (;;) {
    cap = cap ? cap * 2 : 4096;
    if (cap > limit + 1) cap = limit + 1;
    unsigned char *next = realloc(buf, cap);
    if (!next) break;
    buf = next;
    z.next_out = buf + z.total_out;
    z.avail_out = (uInt)(cap - z.total_out);
    int rc = inflate(&z, Z_NO_FLUSH);
    if (z.total_out > limit) break;
    if (rc == Z_STREAM_END && !z.avail_in) { ok = 1; break; }
    if (rc != Z_OK || z.avail_out) break;
  }
  *used = z.total_out;
  inflateEnd(&z);
  if (!ok) { free(buf); return NULL; }
  return buf;
}

static int b5_parse(j5_doc *doc, const unsigned char *in, size_t n, size_t limit) {
  size_t used;
  unsigned char *s = b5_inflate(in, n, limit, &used);
  return s ? j5_parse(doc, s, used) : -1;
}

typedef struct {
  uint64_t offset, size, crc;
} b5_span;

static int b5_span_at(binary_source *src, const j5_doc *doc, unsigned idx, int paged, b5_span *s) {
  if (j5_count(doc, idx) != (paged ? 3u : 2u) ||
      j5_uint(doc, idx + 1, src->size, &s->offset) || s->offset < B5_HEAD ||
      j5_uint(doc, idx + 2, paged ? B5_CATALOG : B5_PAGE, &s->size) ||
      !s->size || s->size > src->size - s->offset ||
      (paged && j5_uint(doc, idx + 3, UINT32_MAX, &s->crc))) return -1;
  return 0;
}

static unsigned char *b5_section(binary_source *src, const b5_span *s, int paged) {
  unsigned char *raw = malloc((size_t)s->size);
  if (!raw || b5_read(src, s->offset, (size_t)s->size, raw) ||
      (paged && crc32(0, raw, (uInt)s->size) != s->crc)) {
    free(raw);
    return NULL;
  }
  return raw;
}

static int b5_directory(binary_source *src) {
  unsigned char page[B5_HEAD];
  if (b5_read(src, 0, sizeof(page), page) || !(src->version = cndb_native_version(page)) ||
      b5_word(page + 8, 8, 0) != src->size) return -1;
  uint32_t n = b5_u32(page + 16);
  if (!n || n > B5_HEAD - 24 || crc32(0, page + 24, n) != b5_u32(page + 20)) return -1;
  for (unsigned i = 24 + n; i < B5_HEAD; i++) if (page[i]) return -1;
  j5_doc *d = &src->directory;
  if (b5_parse(d, page + 24, n, B5_CATALOG)) return -1;
  unsigned version = j5_field(d, 0, "version");
  const char *label = j5_text(d, version);
  if (src->version == 51 ? (!label || strcmp(label, "5.1")) : version != 0) return -1;
  src->names = j5_field(d, 0, "trajectories");
  src->pages = j5_field(d, 0, "pages");
  unsigned names = src->names, end = d->items[names].next;
  if (!names || d->items[names].kind != '{' || end == names + 1) return -1;
  unsigned groups = src->pages ? j5_count(d, src->pages) : 0;
  if (src->pages && !groups) return -1;
  unsigned *counts = groups ? calloc(groups, sizeof(*counts)) : NULL;
  if (groups && !counts) return -1;
  int rc = -1;
  for (unsigned i = names + 1; i < end; i = d->items[i + 1].next) {
    const char *key = d->items[i].text;
    if (!*key || !strcmp(key, ".") || !strcmp(key, "..") ||
        (strchr(key, '/') && (strcmp(key, "/") || i != names + 1 ||
                              d->items[i + 1].next != end))) goto done;
    if (groups) {
      uint64_t group;
      if (j5_uint(d, i + 1, groups - 1, &group) || ++counts[group] > 128) goto done;
    } else if (d->items[i + 1].kind != '{') goto done;
  }
  uint64_t last = B5_HEAD;
  unsigned p = src->pages + 1;
  for (unsigned i = 0; i < groups; i++, p = d->items[p].next) {
    b5_span span;
    if (!counts[i] || b5_span_at(src, d, p, 1, &span) || span.offset < last) goto done;
    last = span.offset + span.size;
  }
  b5_span root;
  rc = b5_span_at(src, d, j5_field(d, 0, "metadata"), 0, &root);
done:
  free(counts);
  return rc;
}

/* Returns 0 for another file format, 1 for CNDB 5, and -1 for damage. */
static int binary_probe(const char *path, void *raw, binary_source **out) {
  FILE *fp = NULL;
  if (!raw) {
    fp = fopen(path, "rb");
    if (!fp) return -1;
    unsigned char sig[8];
    if (fread(sig, 1, sizeof(sig), fp) != sizeof(sig) || !cndb_native_version(sig)) {
      fclose(fp);
      return 0;
    }
  }
  binary_source *src = calloc(1, sizeof(*src));
  if (!src) {
    if (fp) fclose(fp);
    cndb_raw_close(raw);
    return -1;
  }
  src->refs = 1;
  src->remote = raw;
  src->local = fp;
  if (raw) cndb_raw_stats(raw, NULL, NULL, &src->size);
  else {
#ifdef _WIN32
    if (_fseeki64(fp, 0, SEEK_END)) goto invalid;
    src->size = _ftelli64(fp);
#else
    if (fseeko(fp, 0, SEEK_END)) goto invalid;
    src->size = ftello(fp);
#endif
  }
  if (src->size > INT64_MAX || b5_directory(src)) goto invalid;
  *out = src;
  return 1;
invalid:
  binary_release(src);
  return error("Invalid CNDB 5 directory, length or checksum");
}

static int binary_names(binary_source *src, int (*emit)(const char *, void *), void *arg) {
  j5_doc *d = &src->directory;
  for (unsigned k = src->names + 1; k < d->items[src->names].next; k = d->items[k+1].next)
    if (emit(d->items[k].text, arg)) return -1;
  return 0;
}

/* Resolve just the requested descriptor page. Its keys and their order
 * must agree with the names advertised by the front directory. */
static int b5_descriptors(binary_source *src, const char *name, j5_doc *page) {
  j5_doc *d = &src->directory;
  unsigned item = j5_field(d, src->names, name);
  uint64_t group;
  if (!item || j5_uint(d, item, UINT_MAX, &group)) return -1;
  unsigned p = src->pages + 1;
  for (unsigned i = 0; i < group; i++) p = d->items[p].next;
  b5_span span;
  if (b5_span_at(src, d, p, 1, &span)) return -1;
  unsigned char *bytes = b5_section(src, &span, 1);
  if (!bytes) return -1;
  int rc = b5_parse(page, bytes, (size_t)span.size, B5_CATALOG);
  free(bytes);
  if (rc) return -1;
  unsigned k = 1;
  for (unsigned i = src->names + 1; i < d->items[src->names].next; i = d->items[i+1].next) {
    uint64_t current;
    if (j5_uint(d, i + 1, UINT_MAX, &current)) return -1;
    if (group != current) continue;
    if (k >= page->used || strcmp(d->items[i].text, page->items[k].text) ||
        page->items[k+1].kind != '{') return -1;
    k = page->items[k+1].next;
  }
  return k == page->used ? 0 : -1;
}

static int b5_labels(handle_t *h, j5_doc *d, unsigned entry, unsigned count) {
  uint64_t first, step, last = 0;
  const char *prefix = j5_text(d, j5_field(d, entry, "prefix"));
  if (!prefix || (*prefix && strcmp(prefix, "t_")) ||
      j5_uint(d, j5_field(d, entry, "first"), INT64_MAX, &first) ||
      j5_uint(d, j5_field(d, entry, "step"), INT64_MAX, &step) ||
      (step && count - 1 > (INT64_MAX - first) / step)) return -1;
  unsigned char *ids = NULL;
  int rc = -1;
  if (!step) {
    binary_source *src = h->binary->src;
    b5_span span;
    if (b5_span_at(src, d, j5_field(d, entry, "ids"), 0, &span)) return -1;
    unsigned char *bytes = b5_section(src, &span, 0);
    if (!bytes) return -1;
    size_t used;
    ids = b5_inflate(bytes, (size_t)span.size, count * 8, &used);
    free(bytes);
    if (!ids || used != count * 8) goto done;
  }
  for (unsigned i = 0; ids && i < count; i++) {
    uint64_t id = b5_word(ids + i*8, 8, 0);
    if (id > INT64_MAX || (!i && id != first) || (i && id <= last)) goto done;
    last = id;
  }
  /* A regularly sampled trajectory needs no frame table. In particular
   * do not allocate one string per frame to open a ten-million-row file. */
  h->binary->first = first;
  h->binary->step = step;
  h->binary->ids = ids;
  strcpy(h->binary->prefix, prefix);
  h->nf = (int)count;
  ids = NULL;
  rc = 0;
done:
  free(ids);
  return rc;
}

static int b5_layout(handle_t *h, j5_doc *d, unsigned entry) {
  binary_track *t = h->binary;
  uint64_t beads, count, offset;
  /* A 5.1 assembly may include unchanged 5.0 tracks. */
  unsigned codec = j5_field(d, entry, "codec");
  if (codec) {
    const char *name = j5_text(d, codec);
    if (t->src->version != 51 || !name || strcmp(name, "adaptive")) return -1;
    t->adaptive = 1;
  }
  const char *dtype = j5_text(d, j5_field(d, entry, "dtype"));
  if (!dtype || strlen(dtype) != 3 || !strchr("<>", dtype[0]) ||
      dtype[1] != 'f' || !strchr("48", dtype[2])) return -1;
  t->bytes = dtype[2] - '0';
  t->big = dtype[0] == '>';
  if (j5_uint(d, j5_field(d, entry, "beads"), B5_PAGE / (3*t->bytes), &beads) || !beads ||
      j5_uint(d, j5_field(d, entry, "count"), 10000000, &count) || !count ||
      j5_uint(d, j5_field(d, entry, "offset"), t->src->size, &offset) || offset < B5_HEAD)
    return -1;
  h->n = (int)beads;
  t->tiles = (unsigned)((beads + B5_TILE - 1) / B5_TILE);
  t->width = (unsigned)((beads + t->tiles - 1) / t->tiles);
  t->tiles = (unsigned)((beads + t->width - 1) / t->width);
  unsigned segments = j5_field(d, entry, "segments"), slots = j5_field(d, entry, "slots");
  if (!!segments == !!slots) return -1;
  unsigned parts = slots ? 1 : j5_count(d, segments);
  if (!parts || parts > 64) return -1;
  t->parts = parts;
  unsigned k = segments + 1;
  int first = 0;
  for (unsigned i = 0; i < parts; i++) {
    binary_segment *seg = &t->segments[i];
    uint64_t end = count;
    if (segments) {
      if (j5_count(d, k) != 2 || j5_uint(d, k + 1, count, &end)) return -1;
      slots = k + 2;
      k = d->items[k].next;
    }
    if ((int)end <= first || j5_count(d, slots) != t->tiles) return -1;
    seg->slots = calloc(t->tiles, sizeof(*seg->slots));
    if (!seg->slots) return -1;
    seg->base = offset;
    seg->first = first;
    seg->end = (int)end;
    for (unsigned j = 0; j < t->tiles; j++) {
      unsigned n = j + 1 < t->tiles ? t->width : (unsigned)beads - j*t->width;
      uint64_t length;
      if (j5_uint(d, slots + 1 + j, 8 + 3*n*t->bytes, &length) || length <= 8) return -1;
      seg->slots[j] = (uint32_t)length;
      seg->stride += (uint32_t)length;
    }
    uint64_t size = (end - first)*seg->stride;
    if (size > t->src->size - offset) return -1;
    offset += size;
    first = seg->end;
  }
  return (uint64_t)first == count ? b5_labels(h, d, entry, (unsigned)count) : -1;
}

/* The bit counts below are bounded by B5_TILE rows of three 64-bit words.
 * Validate the entire packed stream before reading any individual field. */
static int b5_padded(const unsigned char *p, unsigned bits) {
  return bits % 8 && (p[bits/8] >> (bits%8));
}

static uint64_t b5_field_bits(const unsigned char *p, unsigned *bit, unsigned width) {
  uint64_t value = 0;
  for (unsigned used = 0; used < width;) {
    unsigned start = *bit % 8, take = 8 - start;
    if (take > width - used) take = width - used;
    value |= (uint64_t)((p[*bit/8] >> start) & ((1u << take) - 1)) << used;
    *bit += take;
    used += take;
  }
  return value;
}

static int b5_packed(const unsigned char *p, unsigned size, unsigned n, unsigned w,
                     int masked, float *xyz) {
  const unsigned char *mask = NULL;
  unsigned count = n;
  if (masked) {
    unsigned bytes = (n + 7)/8;
    if (size < bytes || b5_padded(p, n)) return -1;
    mask = p;
    for (unsigned i = 0; i < n; i++) count -= (mask[i/8] >> (i%8)) & 1u;
    p += bytes;
    size -= bytes;
  }
  uint64_t prev[3] = {0};
  if (count) {
    if (size < 3*w) return -1;
    /* Packed origins, unlike raw coordinates, are always little-endian. */
    for (unsigned a = 0; a < 3; a++) prev[a] = b5_word(p + a*w, w, 0);
    p += 3*w;
    size -= 3*w;
  }
  const unsigned char *axes = p;
  unsigned bits = 0;
  if (count > 1) {
    if (size < 6) return -1;
    for (unsigned a = 0; a < 3; a++) {
      if (axes[a] >= 8*w || axes[a] + axes[a+3] > 8*w) return -1;
      bits += (count-1) * axes[a+3];
    }
    p += 6;
    size -= 6;
  }
  if (size != (bits+7)/8 || b5_padded(p, bits)) return -1;
  unsigned bit = 0, observed = 0;
  for (unsigned i = 0; i < n; i++) {
    if (mask && (mask[i/8] & (1u << (i%8)))) {
      xyz[3*i] = xyz[3*i+1] = xyz[3*i+2] = NAN;
      continue;
    }
    for (unsigned a = 0; a < 3; a++) {
      if (observed) {
        uint64_t zz = b5_field_bits(p, &bit, axes[a+3]);
        prev[a] += ((zz >> 1) ^ (0ULL - (zz & 1))) << axes[a];
      }
      xyz[3*i+a] = (float)b5_real(prev[a], w);
    }
    observed++;
  }
  return 0;
}

static int b5_decode(const unsigned char *p, unsigned size, unsigned n,
                     const binary_track *t, float *xyz) {
  unsigned width = t->bytes, items = n*3, cut = items*(width-2);
  if (size == items*width) {
    for (unsigned i = 0; i < items; i++)
      xyz[i] = (float)b5_real(b5_word(p+i*width, width, t->big), width);
    return 0;
  }
  if (t->adaptive) {
    if (size < 2 || size > items*width) return -1;
    unsigned tag = *p++;
    size--;
    if (tag == 3 || tag == 4) return b5_packed(p, size, n, width, tag == 4, xyz);
    if (tag == 2) {
      size_t length;
      unsigned char *planes = b5_inflate(p, size, items*width, &length);
      if (!planes || length != items*width) { free(planes); return -1; }
      for (unsigned i = 0; i < items; i++) {
        unsigned char word[8];
        for (unsigned j = 0; j < width; j++) word[j] = planes[j*items+i];
        xyz[i] = (float)b5_real(b5_word(word, width, t->big), width);
      }
      free(planes);
      return 0;
    }
    if (tag != 1) return -1; /* 1 wraps the compressed 5.0 predictor below. */
  }
  if (size <= cut || size >= items*width) return -1;
  size_t used;
  unsigned char *upper = b5_inflate(p + cut, size - cut, 2*items, &used);
  if (!upper || used != 2*items) { free(upper); return -1; }
  /* Undo the byte planes and the modular, per-axis delta on IEEE words.
   * There is no temporal predictor and no need to read preceding frames. */
  uint64_t prev[3] = {0};
  for (unsigned i = 0; i < items; i++) {
    uint64_t v = upper[i+items]*256u + upper[i];
    for (int j = (int)width - 3; j >= 0; j--) v = (v << 8) | p[j*items + i];
    prev[i%3] += (v >> 1) ^ (0ULL - (v & 1));
    xyz[i] = (float)b5_real(prev[i%3], width);
  }
  free(upper);
  return 0;
}

static int binary_frame(handle_t *h, int row, float *coords) {
  binary_track *t = h->binary;
  if (row < 0 || row >= h->nf) return -1;
  binary_segment *s = t->segments;
  while (row >= s->end) s++;
  uint64_t offset = s->base + (uint64_t)(row - s->first)*s->stride;
  unsigned char *frame = malloc(s->stride);
  int rc = -1;
  if (!frame || b5_read(t->src, offset, s->stride, frame)) goto done;
  const unsigned char *p = frame;
  for (unsigned i = 0; i < t->tiles; i++) {
    unsigned size = b5_u32(p), crc = b5_u32(p+4);
    unsigned char label[8];
    for (int j = 0; j < 4; j++) {
      label[j] = (unsigned char)((unsigned)row >> (j*8));
      label[j+4] = (unsigned char)(i >> (j*8));
    }
    if (size > s->slots[i] - 8 || crc32(crc32(0, label, 8), p+8, size) != crc) goto done;
    for (unsigned k = size+8; k < s->slots[i]; k++) if (p[k]) goto done;
    unsigned n = i + 1 < t->tiles ? t->width : (unsigned)h->n - i*t->width;
    if (b5_decode(p+8, size, n, t, coords + 3*i*t->width)) goto done;
    p += s->slots[i];
  }
  rc = 0;
done:
  free(frame);
  if (rc) error("Invalid CNDB 5 tile, checksum or byte range");
  return rc;
}

static int b5_digit(unsigned char c) {
  if (c >= 'A' && c <= 'Z') return c - 'A';
  if (c >= 'a' && c <= 'z') return c - 'a' + 26;
  if (c >= '0' && c <= '9') return c - '0' + 52;
  return c == '+' ? 62 : c == '/' ? 63 : -1;
}

static unsigned char *b5_base64(const char *s, size_t *length) {
  if (!s) return NULL;
  size_t n = strlen(s);
  if (n % 4) return NULL;
  unsigned char *data = malloc(n/4*3 + 1);
  if (!data) return NULL;
  size_t j = 0;
  for (size_t i = 0; i < n; i+=4) {
    int a = b5_digit(s[i]), b = b5_digit(s[i+1]);
    int c = b5_digit(s[i+2]), e = b5_digit(s[i+3]);
    if (a < 0 || b < 0) goto fail;
    data[j++] = (unsigned char)((a << 2) | (b >> 4));
    if (c < 0) {
      if (i+4 != n || s[i+2] != '=' || s[i+3] != '=' || (b & 15)) goto fail;
      break;
    }
    data[j++] = (unsigned char)((b << 4) | (c >> 2));
    if (e < 0) {
      if (i+4 != n || s[i+3] != '=' || (c & 3)) goto fail;
      break;
    }
    data[j++] = (unsigned char)((c << 6) | e);
  }
  data[j] = 0;
  *length = j;
  return data;
fail:
  free(data);
  return NULL;
}

static int b5_strings(handle_t *h, j5_doc *d, unsigned contents) {
  if (j5_count(d, contents) != (unsigned)h->n) return -1;
  unsigned idx = contents + 1;
  for (int i = 0; i < h->n; i++, idx = d->items[idx].next) {
    const char *v = j5_text(d, idx);
    if (v) {
      if (set_type(&h->atoms[i], v)) return -1;
    } else {
      if (j5_count(d, idx) != 1) return -1;
      size_t n;
      unsigned char *s = b5_base64(j5_text(d, idx+1), &n);
      int rc = !s || memchr(s, 0, n) || set_type(&h->atoms[i], (char *)s);
      free(s);
      if (rc) return -1;
    }
  }
  return 0;
}

static int b5_array(handle_t *h, j5_doc *d, unsigned node, int genomic) {
  unsigned data = j5_field(d, node, "data");
  if (j5_count(d, data) != 3) return -1;
  const char *kind = j5_text(d, data+1);
  unsigned shape_idx = data + 2;
  uint64_t dim;
  if (!kind || j5_count(d, shape_idx) != (genomic ? 2u : 1u) ||
      j5_uint(d, shape_idx + 1, INT_MAX, &dim) || dim != (unsigned)h->n ||
      (genomic && (j5_uint(d, shape_idx + 2, 2, &dim) || dim != 2))) return -1;
  unsigned content = d->items[shape_idx].next;
  if (!genomic && (!strcmp(kind, "utf8") || !strcmp(kind, "bytes")))
    return b5_strings(h, d, content);
  if (strlen(kind) < 3 || !strchr("<>|", *kind) || !isdigit((unsigned char)kind[2])) return -1;
  char *end;
  unsigned long width = strtoul(kind + 2, &end, 10);
  int string = kind[1] == 'S';
  if (*end || !width || width > 4096 || (string && genomic)) return -1;
  if (!string && !(kind[1] == 'f' ? (width == 4 || width == 8) :
        (strchr("iu", kind[1]) && (width == 1 || width == 2 || width == 4 || width == 8)))) return -1;
  size_t size;
  unsigned char *bytes = b5_base64(j5_text(d, content), &size);
  int result = -1, exact = 1;
  size_t count = (size_t)h->n * (genomic ? 2 : 1);
  if (!bytes || count > B5_PAGE / width || size != count*width) goto done;
  if (genomic && !(h->intervals = calloc(h->n, sizeof(*h->intervals)))) goto done;
  for (size_t i = 0; i < count; i++) {
    unsigned char *item = bytes + i*width;
    if (string) {
      char label[4097];
      memcpy(label, item, width);
      label[width] = 0;
      if (set_type(h->atoms + i, label)) goto done;
      continue;
    }
    uint64_t raw = b5_word(item, (unsigned)width, kind[0] == '>');
    double v;
    if (kind[1] == 'f') v = b5_real(raw, (unsigned)width);
    else if (kind[1] == 'i' && (raw >> (width*8 - 1)))
      v = -(double)((~raw & (UINT64_MAX >> (64-width*8)))) - 1.0;
    else v = (double)raw;
    if (!isfinite(v) || fabs(v) > FLT_MAX) goto done;
    if (!genomic) {
      char label[64];
      if (trunc(v) != v || fabs(v) >= 0x1p53) goto done;
      snprintf(label, sizeof(label), "%.0f", v);
      if (set_type(h->atoms + i, label)) goto done;
    } else {
      h->intervals[i/2][i%2] = v;
      if (v < 0 || v >= 0x1p53 || trunc(v) != v) exact = 0;
      if (i%2) {
        h->atoms[i/2].occupancy = (float)v;
        if (!v && !h->intervals[i/2][0]) exact = 0;
      } else h->atoms[i/2].bfactor = (float)v;
    }
  }
  if (genomic) {
    h->has_genomic_positions = 1;
    if (!exact) { free(h->intervals); h->intervals = NULL; }
  }
  result = 0;
done:
  free(bytes);
  return result;
}

static int b5_annotations(handle_t *h, j5_doc *d, unsigned entry) {
  binary_source *src = h->binary->src;
  b5_span span;
  if (b5_span_at(src, d, j5_field(d, entry, "metadata"), 0, &span)) return -1;
  unsigned char *raw = b5_section(src, &span, 0);
  if (!raw) return -1;
  j5_doc meta = {0};
  int invalid = b5_parse(&meta, raw, (size_t)span.size, B5_PAGE);
  free(raw);
  if (!invalid) {
    unsigned children = j5_field(&meta, 0, "children");
    unsigned attrs = j5_field(&meta, 0, "attrs");
    unsigned types = j5_field(&meta, children, "types");
    unsigned ranges = j5_field(&meta, children, "_ndb_genomic_intervals");
    if (!ranges) ranges = j5_field(&meta, children, "genomic_position");
    invalid = !children || !attrs || meta.items[children].kind != '{' || meta.items[attrs].kind != '{' ||
              (types && b5_array(h, &meta, types, 0)) ||
              (ranges && b5_array(h, &meta, ranges, 1));
  }
  j5_free(&meta);
  return invalid ? -1 : 0;
}

static int binary_select(handle_t *h, binary_source *src, const char *name) {
  j5_doc page = {0}, *d = &src->directory;
  unsigned records = src->names;
  int rc = -1;
  if (!name || !*name) {
    if (d->items[records+2].next != d->items[records].next) {
      h->needs_choice = 1;
      return error("Choose a CNDB 5 trajectory");
    }
    name = d->items[records+1].text;
  }
  if (src->pages) {
    if (b5_descriptors(src, name, &page)) goto done;
    d = &page;
    records = 0;
  }
  unsigned entry = j5_field(d, records, name);
  if (!entry || !(h->binary = calloc(1, sizeof(binary_track)))) goto done;
  h->binary->src = src;
  src->refs++;
  if (b5_layout(h, d, entry)) goto done;
  h->atoms = calloc(h->n, sizeof(*h->atoms));
  if (!h->atoms) goto done;
  for (int i = 0; i < h->n; i++) atom_default(h->atoms+i, i);
  if (b5_annotations(h, d, entry)) goto done;
  strcpy(h->format.version, src->version == 51 ? "5.1" : "5.0");
  h->format.indexed = 1;
  rc = 0;
done:
  j5_free(&page);
  if (rc) error("Cannot open CNDB 5 trajectory: check name, layout, frame IDs and annotations");
  return rc;
}
