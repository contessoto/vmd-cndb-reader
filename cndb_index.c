/* Embedded CNDB hdf5-indexer catalogs. Only the names are used: HDF5 itself
 * resolves object headers and reads coordinates, types and filter metadata. */
#include "cndb_index.h"
#include "cndb_http.h"
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

/* Large public CNDBs may have millions of frame names. Expand gzip in small
 * windows and store only packed NUL-terminated keys, never an entire JSON tree.
 * Unsupported/oversized catalogs defer to HDF5 enumeration. */
#define MAX_PAYLOAD (64u * 1024u * 1024u)
#define MAX_JSON (256u * 1024u * 1024u)
#define MAX_KEYS (64u * 1024u * 1024u)
#define MAX_GROUPS 16384u
#define MAX_NAME 4096u

typedef struct {
  char *name;
  size_t start, end;
  size_t links, frames;
} trajectory_t;

struct cndb_catalog {
  trajectory_t *groups;
  size_t count;
  char *keys;
  size_t used, capacity;
};

typedef struct {
  z_stream z;
  unsigned char window[64 * 1024];
  const unsigned char *next, *end;
  int finished;
} input_t;

/* Return -1 at end of stream and -2 for malformed/truncated gzip or limits. */
static int peek(input_t *in) {
  while (in->next == in->end) {
    if (in->finished) return -1;
    in->z.next_out = in->window;
    in->z.avail_out = sizeof(in->window);
    int rc = inflate(&in->z, Z_NO_FLUSH);
    if (rc == Z_STREAM_END) {
      if (in->z.avail_in) return -2;
      in->finished = 1;
    } else if (rc != Z_OK) return -2;
    if (in->z.total_out > MAX_JSON) return -2;
    in->next = in->window;
    in->end = in->z.next_out;
  }
  return *in->next;
}

static int token(input_t *in) {
  int c;
  while ((c = peek(in)) == ' ' || c == '\n' || c == '\t' || c == '\r') in->next++;
  return c;
}

static int consume(input_t *in, int expected) {
  if (token(in) != expected) return 0;
  in->next++;
  return 1;
}

/* The writer emits a flat map of group paths to {child name: object offset}.
 * Reject unsupported escapes instead of interpreting them as HDF5 names. */
static int read_name(input_t *in, char *name) {
  if (!consume(in, '"')) return -1;
  size_t n = 0;
  int c;
  while ((c = peek(in)) != '"') {
    if (c < 0x20 || n >= MAX_NAME - 1) return -1;
    in->next++;
    if (c == '\\') {
      c = peek(in);
      if (c != '/' && c != '"' && c != '\\') return -1;
      in->next++;
    }
    name[n++] = (char)c;
  }
  in->next++;
  name[n] = '\0';
  return consume(in, ':') ? 0 : -1;
}

static int skip_offset(input_t *in) {
  int c = token(in);
  if (c < '0' || c > '9') return -1;
  in->next++;
  if (c == '0') return 0;
  while ((c = peek(in)) >= '0' && c <= '9') in->next++;
  return 0;
}

static int is_frame_key(const char *key) {
  const char *digits = !strncmp(key, "t_", 2) ? key + 2 : key;
  return *digits && !digits[strspn(digits, "0123456789")];
}

static int add_frame(cndb_catalog *cat, const char *key) {
  size_t len = strlen(key) + 1;
  if (len > MAX_KEYS - cat->used) return -1;
  if (cat->used + len > cat->capacity) {
    size_t capacity = cat->capacity ? 2 * cat->capacity : MAX_NAME;
    char *keys = realloc(cat->keys, capacity);
    if (!keys) return -1;
    cat->keys = keys;
    cat->capacity = capacity;
  }
  memcpy(cat->keys + cat->used, key, len);
  cat->used += len;
  return 0;
}

static int parse_group(input_t *in, cndb_catalog *cat) {
  char path[MAX_NAME], key[MAX_NAME];
  if (read_name(in, path) || path[0] != '/' || !consume(in, '{')) return -1;
  const char *name = NULL;
  int root = !strcmp(path, "/");
  if (root) name = "/";
  else {
    char *suffix = strchr(path + 1, '/');
    /* An index maps both numeric groups and datasets to raw offsets. Let
     * HDF5 resolve ambiguous numeric group names, regardless of JSON order. */
    if (suffix) *suffix = '\0';
    if (is_frame_key(path + 1)) return -1;
    if (suffix && suffix != path + 1 && !strcmp(suffix + 1, "spatial_position"))
      name = path + 1;
  }
  size_t start = cat->used, links = 0, frames = 0;
  int index_listed = 0;
  if (!consume(in, '}')) {
    do {
      if (read_name(in, key) || skip_offset(in)) return -1;
      links++;
      if (root && !strcmp(key, "_index")) index_listed = 1;
      if (name && is_frame_key(key)) {
        if (add_frame(cat, key)) return -1;
        frames++;
      }
    } while (consume(in, ','));
    if (!consume(in, '}')) return -1;
  }
  if (!name) return 0;
  if (cat->count >= MAX_GROUPS) return -1;
  for (size_t i = 0; i < cat->count; i++)
    if (!strcmp(cat->groups[i].name, name)) return -1;
  trajectory_t *groups = realloc(cat->groups, (cat->count + 1) * sizeof(*groups));
  if (!groups) return -1;
  cat->groups = groups;
  trajectory_t *group = &groups[cat->count];
  group->name = strdup(name);
  if (!group->name) return -1;
  group->start = start;
  group->end = cat->used;
  /* OpenMiChroM indexes the file before adding /_index. Some older
   * indexers include the index itself as an ordinary child. */
  group->links = links + (root && !index_listed);
  group->frames = frames;
  cat->count++;
  return 0;
}

static int parse_index(input_t *in, cndb_catalog *cat) {
  if (!consume(in, '{')) return -1;
  do {
    if (parse_group(in, cat)) return -1;
  } while (consume(in, ','));
  return consume(in, '}') && token(in) == -1 && cat->used ? 0 : -1;
}

static const trajectory_t *find_group(const cndb_catalog *cat, const char *name) {
  if (!cat || !name) return NULL;
  for (size_t i = 0; i < cat->count; i++)
    if (!strcmp(cat->groups[i].name, name)) return &cat->groups[i];
  return NULL;
}

static int links_match(const trajectory_t *entry, hid_t group) {
  /* Legacy symbol tables count links by walking the entire on-disk B-tree.
   * That can require thousands of HTTP requests. Bound those checks to small
   * groups. Modern dense and compact groups have a direct count. */
  if (entry->links > 32) {
#if H5_VERSION_GE(1, 12, 0)
    H5O_native_info_t object;
    if (H5Oget_native_info(group, &object, H5O_NATIVE_INFO_HDR) < 0) return 0;
#else
    H5O_info_t object;
    if (H5Oget_info(group, &object) < 0) return 0;
#endif
    if (object.hdr.version == 1) return 1;
  }
  H5G_info_t info;
  return H5Gget_info(group, &info) >= 0 && info.nlinks == entry->links;
}

int cndb_catalog_matches(const cndb_catalog *cat, const char *name, hid_t group, hid_t spatial) {
  const trajectory_t *entry = find_group(cat, name);
  if (!entry || !links_match(entry, spatial)) return 0;
  htri_t present = H5Aexists(group, "frame_count");
  if (present <= 0) return present == 0;
  hid_t attr = H5Aopen(group, "frame_count", H5P_DEFAULT);
  if (attr < 0) return 0;
  hid_t space = H5Aget_space(attr);
  unsigned long long count;
  int match = space >= 0 && H5Sget_simple_extent_npoints(space) == 1 &&
              H5Aread(attr, H5T_NATIVE_ULLONG, &count) >= 0 && count == entry->frames;
  if (space >= 0) H5Sclose(space);
  H5Aclose(attr);
  return match;
}

cndb_catalog *cndb_catalog_load(hid_t file) {
  if (H5Lexists(file, "/_index", H5P_DEFAULT) <= 0) return NULL;
  hid_t dataset = H5Dopen2(file, "/_index", H5P_DEFAULT);
  if (dataset < 0) return NULL;
  haddr_t offset = H5Dget_offset(dataset);
  hsize_t length = H5Dget_storage_size(dataset);
  H5Dclose(dataset);
  if (offset == HADDR_UNDEF || length < 2 || length > MAX_PAYLOAD) return NULL;

  unsigned char *payload = malloc((size_t)length);
  cndb_catalog *cat = calloc(1, sizeof(*cat));
  if (!payload || !cat || cndb_http_read(file, offset, (size_t)length, payload)) goto failed;
  input_t in = {0};
  int gzip = payload[0] == 0x1f && payload[1] == 0x8b;
  if (gzip) {
    in.z.next_in = payload;
    in.z.avail_in = (uInt)length;
    if (inflateInit2(&in.z, MAX_WBITS + 16) != Z_OK) goto failed;
  } else {
    in.next = payload;
    in.end = payload + length;
    in.finished = 1;
  }
  int rc = parse_index(&in, cat);
  if (gzip) inflateEnd(&in.z);
  if (rc) goto failed;
  const trajectory_t *root = find_group(cat, "/");
  if (!root) goto failed;
  hid_t group = H5Gopen2(file, "/", H5P_DEFAULT);
  if (group < 0) goto failed;
  int current = links_match(root, group);
  H5Gclose(group);
  if (!current) goto failed;
  free(payload);
  return cat;

failed:
  free(payload);
  cndb_catalog_free(cat);
  return NULL;
}

void cndb_catalog_free(cndb_catalog *cat) {
  if (!cat) return;
  for (size_t i = 0; i < cat->count; i++) free(cat->groups[i].name);
  free(cat->groups);
  free(cat->keys);
  free(cat);
}

int cndb_catalog_names(cndb_catalog *cat, cndb_visit visit, void *ctx) {
  if (!cat || !visit) return -1;
  for (size_t i = 0; i < cat->count; i++) {
    const trajectory_t *group = &cat->groups[i];
    if (group->start != group->end && visit(group->name, ctx)) return -1;
  }
  return 0;
}

int cndb_catalog_frames(cndb_catalog *cat, const char *trajectory, cndb_visit visit, void *ctx) {
  if (!cat || !trajectory || !visit) return -1;
  const trajectory_t *group = find_group(cat, trajectory);
  if (!group) return -1;
  for (size_t pos = group->start; pos < group->end;) {
    const char *key = cat->keys + pos;
    if (visit(key, ctx)) return -1;
    pos += strlen(key) + 1;
  }
  return 0;
}
