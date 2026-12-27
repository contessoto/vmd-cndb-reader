/* Read-only HTTP range transport for CNDB. Uses the host's HDF5 and libcurl.
 * The CNDB index read in cndb_index.c follows Jim Robinson's hdf5-indexer,
 * which builds on Jonathan J. Helmus's pyfive. */
#include "cndb_http.h"
#if H5_VERSION_GE(1, 14, 0)
#include <H5FDdevelop.h>
#endif
#include <curl/curl.h>
#include <errno.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#define BLOCK_SIZE (32u * 1024u)
#define BLOCK_COUNT 256u
#define MAX_TRANSFER (4u * 1024u * 1024u)

typedef unsigned long long offset_t;

typedef struct {
  offset_t start;
  uint64_t used;
  unsigned char *data;
} block_t;

typedef struct {
  H5FD_t base; /* HDF5 requires the public driver fields first. */
  CURL *curl;
  haddr_t eoa;
  int calu;
  offset_t size, requests, bytes;
  char etag[512], modified[128];
  block_t cache[BLOCK_COUNT];
  uint64_t clock;
} remote_t;

typedef struct {
  char range[128], etag[512], modified[128], encoding[64];
  unsigned char *data;
  size_t capacity, received;
} response_t;

static hid_t driver_id = H5I_INVALID_HID;

static int fail(const char *message) {
  fprintf(stderr, "cndb: HTTP range read failed: %s\n", message);
  return -1;
}

/* Header callbacks also receive proxy and redirect headers. Only the final
 * HTTP response describes the bytes being transferred. */
static size_t header(char *line, size_t size, size_t count, void *user) {
  response_t *r = user;
  size_t n = size * count;
  if (n >= 5 && !strncasecmp(line, "HTTP/", 5)) {
    r->range[0] = r->etag[0] = r->modified[0] = r->encoding[0] = '\0';
    r->received = 0;
    return n;
  }
  struct field { const char *name; char *value; size_t capacity; };
  const struct field fields[] = {
    {"Content-Range:", r->range, sizeof(r->range)},
    {"ETag:", r->etag, sizeof(r->etag)},
    {"Last-Modified:", r->modified, sizeof(r->modified)},
    {"Content-Encoding:", r->encoding, sizeof(r->encoding)}
  };
  for (size_t i = 0; i < sizeof(fields) / sizeof(fields[0]); i++) {
    size_t start = strlen(fields[i].name), end = n;
    if (n < start || strncasecmp(line, fields[i].name, start)) continue;
    while (start < end && (line[start] == ' ' || line[start] == '\t')) start++;
    while (end > start && strchr(" \t\r\n", line[end - 1])) end--;
    if (*fields[i].value || start == end || end - start >= fields[i].capacity) return 0;
    memcpy(fields[i].value, line + start, end - start);
    fields[i].value[end - start] = '\0';
    break;
  }
  return n;
}

static size_t body(char *data, size_t size, size_t count, void *user) {
  response_t *r = user;
  size_t n = size * count;
  /* Abort immediately if a server ignores Range and sends the entire file. */
  if (!r->range[0] || n > r->capacity - r->received) return 0;
  memcpy(r->data + r->received, data, n);
  r->received += n;
  return n;
}

static int parse_number(char **input, char separator, offset_t *value) {
  char *s = *input, *end;
  if (*s < '0' || *s > '9') return -1;
  errno = 0;
  *value = strtoull(s, &end, 10);
  if (errno || *end != separator) return -1;
  *input = end + 1;
  return 0;
}

static int check_response(remote_t *file, response_t *r, offset_t offset) {
  offset_t first, last, total;
  char *s = r->range;
  if (strncasecmp(s, "bytes ", 6)) return fail("missing or invalid Content-Range");
  s += 6;
  if (parse_number(&s, '-', &first) || parse_number(&s, '/', &last) ||
      parse_number(&s, '\0', &total) || total > INT64_MAX || first != offset ||
      first >= total || last < first || last >= total ||
      last - first + 1 != r->received ||
      r->received != (total - first < r->capacity ? total - first : r->capacity))
    return fail("Content-Range or response length does not match the requested bytes");
  if (r->encoding[0] && strcasecmp(r->encoding, "identity"))
    return fail("server returned encoded bytes instead of the original file");
  if (!file->size) {
    file->size = total;
    strcpy(file->etag, r->etag);
    strcpy(file->modified, r->modified);
  } else if (total != file->size || strcmp(file->etag, r->etag) ||
             strcmp(file->modified, r->modified)) {
    return fail("remote file size, ETag or Last-Modified changed during reading");
  }
  return 0;
}

static int fetch(remote_t *file, offset_t offset, size_t size, void *dest) {
  char range[64];
  response_t r = {.data = dest, .capacity = size};
  snprintf(range, sizeof(range), "%llu-%llu", offset, offset + size - 1);
  if (curl_easy_setopt(file->curl, CURLOPT_RANGE, range) != CURLE_OK ||
      curl_easy_setopt(file->curl, CURLOPT_HEADERDATA, &r) != CURLE_OK ||
      curl_easy_setopt(file->curl, CURLOPT_WRITEDATA, &r) != CURLE_OK)
    return fail("cannot configure byte range");
  file->requests++;
  CURLcode result = curl_easy_perform(file->curl);
  file->bytes += r.received;
  long status = 0;
  curl_easy_getinfo(file->curl, CURLINFO_RESPONSE_CODE, &status);
  if (status && status != 206) {
    fprintf(stderr, "cndb: expected HTTP 206 Partial Content, received %ld\n", status);
    return -1;
  }
  if (result != CURLE_OK) return fail(curl_easy_strerror(result));
  if (status != 206) return fail("missing HTTP 206 response");
  return check_response(file, &r, offset);
}

/* Random metadata and small coordinate reads use an 8 MiB LRU. Coalesce large
 * contiguous reads directly into the caller's buffer without evicting metadata. */
static int read_bytes(remote_t *file, offset_t offset, size_t size, void *dest) {
  if (offset > file->size || size > file->size - offset || (size && !dest))
    return fail("requested bytes lie outside the file");
  unsigned char *out = dest;
  while (size) {
    offset_t start = offset - offset % BLOCK_SIZE;
    block_t *victim = file->cache + file->calu, *block = NULL;
    for (size_t i = 0; i < BLOCK_COUNT; i++) {
      block_t *entry = &file->cache[i];
      if (entry->used && entry->start == start) {
        block = entry;
        break;
      }
      if (i >= (size_t)file->calu && entry->used < victim->used) victim = entry;
    }
    size_t chunk;
    if (!block && size >= 2 * BLOCK_SIZE) {
      chunk = size < MAX_TRANSFER ? size : MAX_TRANSFER;
      if (fetch(file, offset, chunk, out)) return -1;
    } else {
      if (!block) {
        block = victim;
        block->used = 0;
        if (!block->data) block->data = malloc(BLOCK_SIZE);
        if (!block->data) return fail("cannot allocate cache block");
        size_t length = file->size - start < BLOCK_SIZE ? file->size - start : BLOCK_SIZE;
        if (fetch(file, start, length, block->data)) return -1;
        block->start = start;
      }
      block->used = ++file->clock;
      size_t within = offset - start;
      chunk = size < BLOCK_SIZE - within ? size : BLOCK_SIZE - within;
      memcpy(out, block->data + within, chunk);
    }
    size -= chunk;
    offset += chunk;
    out += chunk;
  }
  return 0;
}

static herr_t close_remote(H5FD_t *fd) {
  remote_t *file = (remote_t *)fd;
  for (size_t i = 0; i < BLOCK_COUNT; i++) free(file->cache[i].data);
  curl_easy_cleanup(file->curl);
  curl_global_cleanup();
  free(file);
  return 0;
}

#define CNDB_PROBE "cndb.initial.transfer"
static H5FD_t *open_remote(const char *url, unsigned flags, hid_t fapl, haddr_t maxaddr) {
  if (flags != H5F_ACC_RDONLY || !url) return NULL;
  /* A synchronous H5Fopen takes ownership of an already verified transport.
   * Remove the one-use property before the file's access list is retained. */
  if (fapl > 0 && H5Pexist(fapl, CNDB_PROBE) > 0) {
    remote_t **pending = NULL;
    if (H5Pget(fapl, CNDB_PROBE, &pending) < 0 || H5Premove(fapl, CNDB_PROBE) < 0 ||
        !pending || !*pending) return NULL;
    remote_t *ready = *pending;
    *pending = NULL;
    return &ready->base;
  }
  int secure = !strncasecmp(url, "https://", 8);
  if (!secure && strncasecmp(url, "http://", 7)) return NULL;
  remote_t *file = calloc(1, sizeof(*file));
  if (!file) return NULL;
  if (curl_global_init(CURL_GLOBAL_DEFAULT) != CURLE_OK) {
    free(file);
    return NULL;
  }
  file->curl = curl_easy_init();
  if (!file->curl) goto failed;
#define SET(option, value) do { if (curl_easy_setopt(file->curl, option, value) != CURLE_OK) goto failed; } while (0)
  SET(CURLOPT_URL, url);
#if LIBCURL_VERSION_NUM >= 0x073d00
  SET(CURLOPT_DISALLOW_USERNAME_IN_URL, 1L);
#endif
  SET(CURLOPT_FOLLOWLOCATION, 1L);
  SET(CURLOPT_MAXREDIRS, 5L);
#if LIBCURL_VERSION_NUM >= 0x075500
  SET(CURLOPT_PROTOCOLS_STR, "http,https");
  SET(CURLOPT_REDIR_PROTOCOLS_STR, secure ? "https" : "http,https");
#else
  SET(CURLOPT_PROTOCOLS, (long)(CURLPROTO_HTTP | CURLPROTO_HTTPS));
  SET(CURLOPT_REDIR_PROTOCOLS, (long)(secure ? CURLPROTO_HTTPS : (CURLPROTO_HTTP | CURLPROTO_HTTPS)));
#endif
  SET(CURLOPT_SSL_VERIFYPEER, 1L);
  SET(CURLOPT_SSL_VERIFYHOST, 2L);
  SET(CURLOPT_CONNECTTIMEOUT, 12L);
  SET(CURLOPT_TIMEOUT, 45L);
  SET(CURLOPT_NOSIGNAL, 1L);
  SET(CURLOPT_USERAGENT, "VMD-CNDB/1.0");
  SET(CURLOPT_HEADERFUNCTION, header);
  SET(CURLOPT_WRITEFUNCTION, body);
#undef SET
  /* Probe with the first useful block. A HEAD request cannot prove that
   * the server honors byte ranges. */
  block_t *first = file->cache;
  first->data = malloc(BLOCK_SIZE);
  if (!first->data || fetch(file, 0, BLOCK_SIZE, first->data)) goto failed;
  /* The archived Calu3 upload has a stale v0 EOF and root free-list
   * pointer. Only correct these fields in the read-only view of this exact
   * object. A replacement must go through normal HDF5 inspection. */
  if (!strcmp(url, "https://encode-public.s3.amazonaws.com/2023/02/08/"
                   "c2160dc9-039a-40bc-9470-85a3e1eda7e4/ENCFF577IVZ.cndb") &&
      file->size == 66573058980ULL &&
      !strcmp(file->etag, "\"e6bef7e8221a19cb1becfec4fd513d8e-7937\"") &&
      !memcmp(first->data + 40, "\0\10\0\0\0\0\0\0", 8) &&
      !memcmp(first->data + 680, "HEAP", 4) &&
      !memcmp(first->data + 696, "\xb0\x08\0\0\0\0\0\0", 8)) {
    unsigned char heap[16];
    if (fetch(file, 45454609076ULL + 2240, 16, heap) ||
        memcmp(heap, "\1\0\0\0\0\0\0\0\x40\x02\0\0\0\0\0\0", 16)) goto failed;
    file->calu = 1;
    for (int i = 0; i < 8; i++) first->data[40+i] = (unsigned char)(file->size >> (8*i));
    first->data[696] = 0xc0;
    fprintf(stderr, "cndb: partial Calu3 recovery, only verified groups are listed.\n");
  }
  first->used = ++file->clock;
  return &file->base;
failed:
  close_remote(&file->base);
  return NULL;
}

static haddr_t get_eoa(const H5FD_t *fd, H5FD_mem_t type) {
  return ((const remote_t *)fd)->eoa;
}

static herr_t set_eoa(H5FD_t *fd, H5FD_mem_t type, haddr_t end) {
  ((remote_t *)fd)->eoa = end;
  return 0;
}

static haddr_t get_eof(const H5FD_t *fd, H5FD_mem_t type) {
  return ((const remote_t *)fd)->size;
}

static herr_t get_handle(H5FD_t *fd, hid_t fapl, void **handle) {
  *handle = fd;
  return 0;
}

static herr_t read_remote(H5FD_t *fd, H5FD_mem_t type, hid_t dxpl, haddr_t offset,
                          size_t length, void *dest) {
  return read_bytes((remote_t *)fd, offset, length, dest);
}

static herr_t reject_write(H5FD_t *fd, H5FD_mem_t type, hid_t dxpl, haddr_t offset,
                           size_t length, const void *data) {
  return -1;
}

static const H5FD_class_t http_class = {
#if H5_VERSION_GE(1, 14, 0)
  .version = H5FD_CLASS_VERSION,
  .value = 513,
#endif
  .name = "vmd_cndb_http",
  .maxaddr = INT64_MAX,
  .fc_degree = H5F_CLOSE_WEAK,
  .open = open_remote,
  .close = close_remote,
  .get_eoa = get_eoa,
  .set_eoa = set_eoa,
  .get_eof = get_eof,
  .get_handle = get_handle,
  .read = read_remote,
  .write = reject_write,
  .fl_map = H5FD_FLMAP_SINGLE
};

/* Only rewrite recognized public sharing pages. Direct URLs, including
 * signed object URLs, must be passed byte for byte to libcurl. No credentials
 * or confirmation cookies are collected; final responses must still be 206. */
static const char *share_path(const char *url, const char *base) {
  size_t n = strlen(base);
  return strncasecmp(url, base, n) ? NULL : url + n;
}

static const char *parameter(const char *query, const char *key) {
  size_t n = strlen(key);
  while (query && *query && *query != '#') {
    if (strncmp(query, key, n) == 0 && query[n] == '=') return query + n + 1;
    query += strcspn(query, "&#");
    if (*query == '&') query++;
  }
  return NULL;
}

static size_t token_length(const char *s) {
  if (!s) return 0;
  size_t n = strspn(s, "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_-");
  return !s[n] || strchr("/?&#", s[n]) ? n : 0;
}

char *cndb_download_url(const char *url) {
  if (!url) return NULL;
  const char *origin = strstr(url, "://");
  if (!origin || strcspn(origin + 3, "@/?#") < strcspn(origin + 3, "/?#")) return NULL;
  const char *query = url + strcspn(url, "?#");
  size_t path_length = (size_t)(query - url);
  if (*query == '?') query++;
  const char *drive = share_path(url, "https://drive.google.com/");
  const char *dropbox = share_path(url, "https://www.dropbox.com/");
  if (!dropbox) dropbox = share_path(url, "https://dropbox.com/");
  const char *one = share_path(url, "https://onedrive.live.com/");
  const char *short_one = share_path(url, "https://1drv.ms/");
  if (drive && (!strncmp(drive, "file/d/", 7) || !strncmp(drive, "open?", 5))) {
    const char *id = !strncmp(drive, "file/d/", 7) ? drive + 7 : parameter(query, "id");
    const char *key = parameter(query, "resourcekey");
    size_t n = token_length(id), k = token_length(key);
    if (!n || n > 1024 || (key && (!k || k > 1024))) return NULL;
    if (id == drive + 7 && id[n] == '/') {
      const char *suffix = id + n + 1;
      size_t width = strcspn(suffix, "?#");
      if (width && suffix[width-1] == '/') width--;
      if (width && !(width == 4 && !strncmp(suffix, "view", 4)) &&
          !(width == 7 && !strncmp(suffix, "preview", 7))) return strdup(url);
    }
    char *result = malloc(n + k + 96);
    if (result) snprintf(result, n + k + 96,
                         "https://drive.google.com/uc?export=download&id=%.*s%s%.*s",
                         (int)n, id, key ? "&resourcekey=" : "", (int)k, key ? key : "");
    return result;
  }
  int shared_dropbox = dropbox && (!strncmp(dropbox, "s/", 2) || !strncmp(dropbox, "scl/fi/", 7));
  int shared_one = short_one || (one && (*one == '?' || !strncmp(one, "redir?", 6) ||
                                 !strncmp(one, "view?", 5) || !strncmp(one, "edit?", 5)));
  if (!shared_dropbox && !shared_one) return strdup(url);
  size_t size = strlen(url);
  if (size > SIZE_MAX - 16) return NULL;
  char *out = malloc(size + 16);
  if (!out) return NULL;
  memcpy(out, url, path_length);
  char *next = out + path_length;
  *next++ = '?';
  while (*query && *query != '#') {
    size_t n = strcspn(query, "&#");
    int replace = shared_dropbox ? (!strncmp(query, "dl=", 3) || !strncmp(query, "raw=", 4))
                                 : !strncmp(query, "download=", 9);
    if (n && !replace) {
      memcpy(next, query, n);
      next += n;
      *next++ = '&';
    }
    query += n;
    if (*query == '&') query++;
  }
  strcpy(next, shared_dropbox ? "dl=1" : "download=1");
  return out;
}

hid_t cndb_http_open(const char *url, void **native) {
  *native = NULL;
  if (driver_id < 0 || H5Iget_type(driver_id) != H5I_VFL)
    driver_id = H5FDregister(&http_class);
  if (driver_id < 0) return H5I_INVALID_HID;
  hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
  if (fapl < 0) return H5I_INVALID_HID;
  hid_t file = H5I_INVALID_HID;
  char *download = cndb_download_url(url);
  remote_t *probe = download ? (remote_t *)open_remote(download, H5F_ACC_RDONLY, 0, 0) : NULL;
  if (probe && probe->size >= 8 && !memcmp(probe->cache[0].data, "CNDB5\r\n\032", 8)) {
    *native = probe;
  } else if (probe) {
    remote_t **pending = &probe;
    if (H5Pset_driver(fapl, driver_id, NULL) >= 0 &&
        H5Pinsert2(fapl, CNDB_PROBE, sizeof(pending), &pending,
                   NULL, NULL, NULL, NULL, NULL, NULL) >= 0)
      file = H5Fopen(download, H5F_ACC_RDONLY, fapl);
    if (probe) close_remote(&probe->base);
  }
  free(download);
  H5Pclose(fapl);
  return file;
}

void cndb_raw_close(void *handle) {
  if (handle) close_remote(handle);
}

void cndb_raw_stats(void *handle, offset_t *requests, offset_t *bytes, offset_t *size) {
  remote_t *r = handle;
  if (requests) *requests = r->requests;
  if (bytes) *bytes = r->bytes;
  if (size) *size = r->size;
}

int cndb_raw_read(void *handle, offset_t offset, size_t length, void *dest) {
  remote_t *r = handle;
  if (!length || !dest || offset > r->size || length > r->size - offset) return -1;
  if (!offset && length <= BLOCK_SIZE) {
    memcpy(dest, r->cache[0].data, length);
    return 0;
  }
  /* CNDB 5 already describes exact intervals. Avoid the HDF5 page cache,
   * which would pull unrelated frames on both sides of the selection. */
  while (length) {
    size_t n = length < 64u*1024*1024 ? length : 64u*1024*1024;
    if (fetch(r, offset, n, dest)) return -1;
    dest = (unsigned char *)dest + n;
    offset += n;
    length -= n;
  }
  return 0;
}

static remote_t *remote_handle(hid_t file) {
  if (driver_id < 0) return NULL;
  hid_t fapl = H5Fget_access_plist(file);
  if (fapl < 0) return NULL;
  hid_t id = H5Pget_driver(fapl);
  H5Pclose(fapl);
  void *handle = NULL;
  if (id != driver_id || H5Fget_vfd_handle(file, H5P_DEFAULT, &handle) < 0) return NULL;
  return handle;
}

int cndb_http_stats(hid_t file, offset_t *requests, offset_t *bytes, offset_t *size) {
  remote_t *remote = remote_handle(file);
  if (!remote) return -1;
  if (requests) *requests = remote->requests;
  if (bytes) *bytes = remote->bytes;
  if (size) *size = remote->size;
  return 0;
}

int cndb_http_read(hid_t file, offset_t offset, size_t length, void *data) {
  remote_t *remote = remote_handle(file);
  return remote ? read_bytes(remote, offset, length, data) : -1;
}

int cndb_calu_recovery(hid_t file) {
  remote_t *remote = remote_handle(file);
  return remote && remote->calu;
}

void *cndb_signal_open(const char *url, offset_t size) {
  remote_t *r = (remote_t *)open_remote(url, H5F_ACC_RDONLY, 0, 0);
  if (!r || r->size == size) return r;
  close_remote(&r->base);
  return NULL;
}

int cndb_signal_read(void *handle, offset_t offset, size_t length, void *dest) {
  remote_t *r = handle;
  if (r->requests >= 256 || r->bytes > 128ULL * 1024 * 1024) return -1;
  return read_bytes(r, offset, length, dest);
}

void cndb_signal_close(void *handle) {
  close_remote(handle);
}
