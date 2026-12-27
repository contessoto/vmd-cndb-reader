/* Restricted JSON transport for the CNDB binary directory and annotation
 * pages. Strings are decoded in place; integer fields never pass through
 * a double. No Tcl interpreter, scripts or third-party runtime are used. */
#include <stdint.h>

typedef struct {
  char *text;
  unsigned next;  /* first token following this subtree */
  char kind;
} j5_token;

typedef struct {
  char *buf, *cur, *end;
  j5_token *items;
  unsigned used, capacity;
} j5_doc;

static void j5_free(j5_doc *d) {
  free(d->items);
  free(d->buf);
  memset(d, 0, sizeof(*d));
}

static void j5_space(j5_doc *d) {
  while (d->cur < d->end && strchr(" \t\r\n", *d->cur)) d->cur++;
}

static int j5_hex4(j5_doc *d) {
  if (d->end - d->cur < 4) return -1;
  int code = 0;
  for (int i = 0; i < 4; i++) {
    unsigned char c = *d->cur++;
    if (c >= '0' && c <= '9') code = 16 * code + c - '0';
    else if (c >= 'a' && c <= 'f') code = 16 * code + c - 'a' + 10;
    else if (c >= 'A' && c <= 'F') code = 16 * code + c - 'A' + 10;
    else return -1;
  }
  return code;
}

static char *j5_string(j5_doc *d) {
  char *start = ++d->cur, *out = start;
  while (d->cur < d->end) {
    unsigned char c = *d->cur++;
    if (c == '"') { *out = '\0'; return start; }
    if (c < 32) return NULL;
    if (c >= 128) {
      /* Reject overlong encodings, UTF-16 surrogates and out-of-range scalars. */
      int n = c < 0xe0 ? 1 : c < 0xf0 ? 2 : 3;
      if (c < 0xc2 || c > 0xf4 || d->end - d->cur < n) return NULL;
      unsigned char lead = *d->cur;
      if ((c == 0xe0 && lead < 0xa0) || (c == 0xed && lead >= 0xa0) ||
          (c == 0xf0 && lead < 0x90) || (c == 0xf4 && lead >= 0x90)) return NULL;
      *out++ = c;
      while (n--) {
        c = *d->cur++;
        if ((c & 0xc0) != 0x80) return NULL;
        *out++ = c;
      }
    } else if (c != '\\') {
      *out++ = c;
    } else {
      if (d->cur == d->end) return NULL;
      c = *d->cur++;
      const char *escapes = "\"\\/bfnrt";
      const char *escape = strchr(escapes, c);
      if (escape) { *out++ = "\"\\/\b\f\n\r\t"[escape - escapes]; continue; }
      if (c != 'u') return NULL;
      int v = j5_hex4(d);
      if (v <= 0 || (v >= 0xdc00 && v <= 0xdfff)) return NULL;
      if (v >= 0xd800 && v <= 0xdbff) {
        if (d->end - d->cur < 6 || memcmp(d->cur, "\\u", 2)) return NULL;
        d->cur += 2;
        int low = j5_hex4(d);
        if (low < 0xdc00 || low > 0xdfff) return NULL;
        v = 0x10000 + (v - 0xd800) * 1024 + low - 0xdc00;
      }
      if (v < 128) *out++ = (char)v;
      else {
        if (v < 0x800) *out++ = 0xc0 | (v >> 6);
        else {
          if (v < 0x10000) *out++ = 0xe0 | (v >> 12);
          else {
            *out++ = 0xf0 | (v >> 18);
            *out++ = 0x80 | ((v >> 12) & 63);
          }
          *out++ = 0x80 | ((v >> 6) & 63);
        }
        *out++ = 0x80 | (v & 63);
      }
    }
  }
  return NULL;
}

static int j5_order(const void *a, const void *b) {
  return strcmp(*(const char * const *)a, *(const char * const *)b);
}

static int j5_unique(j5_doc *d, unsigned parent, unsigned count) {
  if (count < 2) return 0;
  const char **names = malloc(count * sizeof(*names));
  if (!names) return -1;
  unsigned k = parent + 1;
  for (unsigned i = 0; i < count; i++) {
    names[i] = d->items[k].text;
    k = d->items[k + 1].next;
  }
  qsort(names, count, sizeof(*names), j5_order);
  int rc = 0;
  for (unsigned i = 1; i < count; i++)
    if (!strcmp(names[i - 1], names[i])) { rc = -1; break; }
  free(names);
  return rc;
}

static int j5_number(j5_doc *d, j5_token *t) {
  char *s = d->cur;
  int integral = *s != '-';
  if (!integral) s++;
  if (*s == '0') s++;
  else {
    if (*s < '1' || *s > '9') return -1;
    while (isdigit((unsigned char)*s)) s++;
  }
  if (*s == '.') {
    integral = 0;
    if (!isdigit((unsigned char)*++s)) return -1;
    while (isdigit((unsigned char)*s)) s++;
  }
  if (*s == 'e' || *s == 'E') {
    integral = 0;
    s++;
    if (*s == '+' || *s == '-') s++;
    if (!isdigit((unsigned char)*s)) return -1;
    while (isdigit((unsigned char)*s)) s++;
  }
  t->kind = integral ? 'u' : 'n';
  t->text = d->cur;
  d->cur = s;
  return 0;
}

static int j5_value(j5_doc *d, unsigned depth) {
  j5_space(d);
  if (d->cur == d->end || depth > 96 || d->used >= 8388608) return -1;
  if (d->used == d->capacity) {
    unsigned size = d->capacity ? d->capacity * 2 : 64;
    j5_token *items = realloc(d->items, size * sizeof(*items));
    if (!items) return -1;
    d->items = items;
    d->capacity = size;
  }
  unsigned i = d->used++;
  char c = *d->cur;
  d->items[i] = (j5_token){NULL, 0, c};
  if (c == '{' || c == '[') {
    unsigned count = 0;
    char close = c == '{' ? '}' : ']';
    d->cur++;
    j5_space(d);
    if (*d->cur != close) {
      for (;;) {
        if (c == '{') {
          if (*d->cur != '"' || j5_value(d, depth + 1)) return -1;
          j5_space(d);
          if (*d->cur != ':') return -1;
          d->cur++;
        }
        if (j5_value(d, depth + 1)) return -1;
        count++;
        j5_space(d);
        if (*d->cur == close) break;
        if (*d->cur != ',') return -1;
        d->cur++;
        j5_space(d);
      }
    }
    d->cur++;
    if (c == '{' && j5_unique(d, i, count)) return -1;
  } else if (c == '"') {
    d->items[i].text = j5_string(d);
    if (!d->items[i].text) return -1;
  } else if (c == 't' || c == 'f' || c == 'n') {
    const char *word = c == 't' ? "true" : c == 'f' ? "false" : "null";
    if (strncmp(d->cur, word, strlen(word))) return -1;
    d->cur += strlen(word);
  } else if (j5_number(d, &d->items[i])) return -1;
  d->items[i].next = d->used;
  return 0;
}

/* Takes ownership of a malloc'd buffer with space for a NUL sentinel. */
static int j5_parse(j5_doc *d, unsigned char *bytes, size_t n) {
  d->cur = d->buf = (char *)bytes;
  d->end = d->cur + n;
  *d->end = '\0';
  if (memchr(bytes, 0, n) || j5_value(d, 0)) return -1;
  j5_space(d);
  return d->cur == d->end && d->items[0].kind == '{' ? 0 : -1;
}

static unsigned j5_field(const j5_doc *d, unsigned obj, const char *name) {
  if (d->items[obj].kind != '{') return 0;
  for (unsigned i = obj + 1; i < d->items[obj].next; i = d->items[i + 1].next)
    if (!strcmp(d->items[i].text, name)) return i + 1;
  return 0;  /* index zero denotes the root object, never a member value */
}

static const char *j5_text(const j5_doc *d, unsigned index) {
  return d->items[index].kind == '"' ? d->items[index].text : NULL;
}

static int j5_uint(const j5_doc *d, unsigned index, uint64_t limit, uint64_t *out) {
  if (d->items[index].kind != 'u') return -1;
  errno = 0;
  unsigned long long value = strtoull(d->items[index].text, NULL, 10);
  if (errno || value > limit) return -1;
  *out = value;
  return 0;
}

static unsigned j5_count(const j5_doc *d, unsigned index) {
  unsigned n = 0;
  if (d->items[index].kind != '[') return 0;
  for (unsigned i = index + 1; i < d->items[index].next; i = d->items[i].next) n++;
  return n;
}
