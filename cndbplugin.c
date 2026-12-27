/* CNDB/NDB compatibility reader for the VMD molfile ABI.
 * Copyright (c) 2026 Angel Mendieta and the vmd-michrom-cndb contributors.
 * Copyright (c) 2026 Center for Theoretical Biological Physics (CTBP).
 * Compatibility implementation (c) 2026 Vinicius Contessoto / CTBP.
 * Diego Barreto Gomes developed the original VMD CNDB reader.
 * No implicit length conversion: legacy MiChroM often stores reduced units.
 *
 * MIT License
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following condition:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <float.h>
#include <limits.h>
#include <errno.h>
#include <hdf5.h>
#include "molfile_plugin.h"
#ifdef VMDCNDB_STREAM
#include "cndb_http.h"
#include "cndb_index.h"
#endif

#define CNDB_READER_NAME "cndb"
#define CNDB_READER_MINOR 10

typedef struct { char *key; off_t offset; } frame_t;
typedef struct { long long start, end; char chain_id[8]; } ndb_site_t;
typedef struct {
  char version[32];
  int packed, indexed, root_table;
} format_t;
typedef struct {
  hid_t file, group, spatial, coordinates;
#ifdef VMDCNDB_STREAM
  struct binary_track *binary;
#endif
  format_t format;
  FILE *text;
  int n, nf, current, nb, failed;
  int has_genomic_positions, needs_choice;
  ndb_site_t *sites;
  double (*intervals)[2];
  float *observed_xyz;
  size_t frame_capacity;
  double scale;
  frame_t *frames;
  molfile_atom_t *atoms;
  int *from, *to;
} handle_t;
static void close_reader(void *ptr);
#ifdef VMDCNDB_STREAM
static void queue_trajectory_choice(const char *path);
#endif
static int error(const char *message) { fprintf(stderr,"%s: %s\n",CNDB_READER_NAME,message);return -1; }
static int digits(const char *s) {
  if(!s || !*s)return 0;
  for(;*s;s++)if(!isdigit((unsigned char)*s))return 0;
  return 1;
}
/* OpenMiChroM accepts both 123 and t_123. Only strip the prefix for
 * validation and ordering, since the original key identifies the dataset. */
static const char *frame_number(const char *key) {
  return strncmp(key, "t_", 2) == 0 ? key + 2 : key;
}

/* Compare decimal keys without integer overflow, using the raw key for ties. */
static int order(const void *pa,const void *pb) {
  const char *a=((const frame_t *)pa)->key,*b=((const frame_t *)pb)->key;
  const char *aa = frame_number(a), *bb = frame_number(b);
  while (*aa == '0' && aa[1]) aa++;
  while (*bb == '0' && bb[1]) bb++;
  size_t na=strlen(aa),nb=strlen(bb);
  if(na!=nb)return na>nb?1:-1;
  int r=strcmp(aa,bb);return r?r:strcmp(a,b);
}
static int add_frame(handle_t *h,const char *key,off_t offset) {
  if (h->nf == INT_MAX) return error("Too many frames for this VMD ABI");
  if ((size_t)h->nf == h->frame_capacity) {
    size_t capacity = h->frame_capacity ? 2 * h->frame_capacity : 64;
    if (capacity > INT_MAX) capacity = INT_MAX;
    if (capacity > (size_t)-1 / sizeof(frame_t)) return error("Frame index too large");
    frame_t *frames = realloc(h->frames, capacity * sizeof(*frames));
    if (!frames) return -1;
    h->frames = frames;
    h->frame_capacity = capacity;
  }
  frame_t *frame = &h->frames[h->nf];
  frame->key = strdup(key);
  if (!frame->key) return -1;
  frame->offset = offset;
  h->nf++;
  return 0;
}
static int shape(hid_t d,int rank,hsize_t *dims) {
  hid_t s=H5Dget_space(d);if(s<0)return -1;
  int ok=H5Sget_simple_extent_ndims(s)==rank && H5Sget_simple_extent_dims(s,dims,NULL)>=0;
  H5Sclose(s);return ok?0:-1;
}

/* Read a scalar attribute written by h5py as fixed ASCII or variable UTF-8.
 * An absent attribute is distinct from a malformed one. */
static int string_attr(hid_t object, const char *name, char *out, size_t size) {
  htri_t present = H5Aexists(object, name);
  if (present <= 0) return present;
  hid_t attr = H5Aopen(object, name, H5P_DEFAULT);
  if (attr < 0) return -1;
  hid_t type = H5Aget_type(attr), space = H5Aget_space(attr);
  int result = -1;
  if (type < 0 || space < 0 || H5Sget_simple_extent_npoints(space) != 1 ||
      H5Tget_class(type) != H5T_STRING) goto done;
  if (H5Tis_variable_str(type) > 0) {
    char *value = NULL;
    if (H5Aread(attr, type, &value) >= 0 && value && strlen(value) < size) {
      strcpy(out, value);
      result = 1;
    }
    if (value) H5free_memory(value);
  } else {
    size_t width = H5Tget_size(type);
    if (!width || width >= size || H5Aread(attr, type, out) < 0) goto done;
    out[width] = 0;
    while (width && out[width-1] == ' ') out[--width] = 0;
    result = 1;
  }
done:
  if (type >= 0) H5Tclose(type);
  if (space >= 0) H5Sclose(space);
  H5Aclose(attr);
  return result;
}

static int version_attr(hid_t obj, char *dest, size_t size) {
  int status = string_attr(obj, "format_version", dest, size);
  if (!status && (H5Aexists(obj, "format") > 0 || H5Aexists(obj, "format_name") > 0))
    status = string_attr(obj, "version", dest, size);
  return status;
}

#ifdef VMDCNDB_STREAM
static int check_hybrid_header(hid_t file, const char *path, int remote, int hybrid);
#endif

/* Version describes the coordinate layout; index presence is independent.
 * Older archives have no version or put it only on /Header. */
static int read_format(hid_t file, format_t *format, const char *path, int remote) {
  int found = version_attr(file, format->version, sizeof(format->version));
  if (!found && H5Lexists(file, "/Header", H5P_DEFAULT) > 0) {
    hid_t header = H5Oopen(file, "/Header", H5P_DEFAULT);
    if (header < 0) return -1;
    found = version_attr(header, format->version, sizeof(format->version));
    H5Oclose(header);
  }
  if (found < 0) return error("Malformed CNDB version attribute");
  if (!found) strcpy(format->version, "legacy");
  else {
    const char *s = format->version;
    if (*s < '0' || *s > '4' || (*s == '4' && strcmp(s, "4.0") && strcmp(s, "4.1")))
      return error("Unsupported CNDB version");
    format->packed = *s++ >= '3';
    for (int part = 0; *s; part++) {
      if (part == 2 || *s++ != '.' || !isdigit((unsigned char)*s))
        return error("Malformed or unsupported CNDB version");
      while (isdigit((unsigned char)*s)) s++;
    }
  }
  format->indexed = H5Lexists(file, "/_index", H5P_DEFAULT) > 0;
  if (format->version[0] == '4') {
    hid_t props = H5Fget_create_plist(file);
    hsize_t block = 0;
    int valid = props >= 0 && H5Pget_userblock(props, &block) >= 0;
    if (props >= 0) H5Pclose(props);
    if (!valid || (!strcmp(format->version, "4.1") && block != 16384))
      return error("Invalid CNDB 4 user block");
    format->indexed = block == 16384;
#ifdef VMDCNDB_STREAM
    if (format->indexed && check_hybrid_header(file, path, remote, !strcmp(format->version, "4.1")))
      return error("Damaged CNDB 4 directory");
#endif
  }
  format->root_table = !format->packed && H5Lexists(file, "/_cndb_offsets", H5P_DEFAULT) > 0;
  return 0;
}

#ifdef VMDCNDB_STREAM
/* A compact index or tensor is local to the selected trajectory. Don't
 * download an entire legacy JSON index to discover these files. */
static cndb_catalog *legacy_catalog(hid_t file, const format_t *format) {
  if (!format->indexed || format->packed || format->root_table ||
      !strcmp(format->version, "2.1") || !strncmp(format->version, "2.1.", 4)) return NULL;
  return cndb_catalog_load(file);
}
#endif

/* A trajectory in v3 stores one tensor rather than a group of frame links. */
static int packed_group(hid_t group) {
  return H5Lexists(group, "coordinates", H5P_DEFAULT) > 0 &&
         H5Lexists(group, "frame_ids", H5P_DEFAULT) > 0;
}

/* Compact tables are optional. If a count marker is present it must match
 * the corresponding HDF5 group; otherwise use the directory instead. */
static int matching_count(hid_t object, const char *name, unsigned long long expected) {
  htri_t present = H5Aexists(object, name);
  if (present <= 0) return !present;
  hid_t attr = H5Aopen(object, name, H5P_DEFAULT);
  if (attr < 0) return 0;
  hid_t space = H5Aget_space(attr);
  unsigned long long count;
  int matches = space >= 0 && H5Sget_simple_extent_npoints(space) == 1 &&
      H5Aread(attr, H5T_NATIVE_ULLONG, &count) >= 0 && count == expected;
  if (space >= 0) H5Sclose(space);
  H5Aclose(attr);
  return matches;
}

/* v3 frame_ids and v2.1 _cndb_offsets[:,0] are the original source labels,
 * not row positions. In particular, gaps must not be filled or renumbered.
 * Never dereference externally supplied object addresses as coordinates. */
static int read_frame_labels(handle_t *h, hsize_t expected) {
  int packed = h->format.packed;
  const char *name = packed ? "frame_ids" : "_cndb_offsets";
  hid_t d = H5Dopen2(h->group, name, H5P_DEFAULT);
  if (d < 0) return -1;
  hid_t t = H5Dget_type(d), file_space = -1, memory = -1;
  hsize_t dims[2];
  char prefix[16] = "";
  int result = -1;
  if (t < 0 || H5Tget_class(t) != H5T_INTEGER || H5Tget_size(t) != 8 ||
      (!strcmp(h->format.version, "4.0") &&
       (H5Tget_sign(t) != H5T_SGN_2 || H5Dget_offset(d) == HADDR_UNDEF)) ||
      shape(d, packed ? 1 : 2, dims) || (!packed && dims[1] != 2) ||
      !dims[0] || dims[0] > 10000000 || (packed && dims[0] != expected) ||
      string_attr(d, "prefix", prefix, sizeof(prefix)) < 0 ||
      (*prefix && strcmp(prefix, "t_"))) goto done;
  if (!packed) {
    if (!matching_count(h->group, "frame_count", dims[0])) goto done;
    if (!h->format.root_table || H5Aexists(d, "link_count") > 0) {
      H5G_info_t spatial;
      if (H5Gget_info(h->spatial, &spatial) < 0 ||
          (!h->format.root_table && dims[0] != spatial.nlinks) ||
          !matching_count(d, "link_count", spatial.nlinks)) goto done;
    }
  }
  hid_t memory_type = H5Tget_sign(t) == H5T_SGN_2 ? H5T_NATIVE_LLONG : H5T_NATIVE_ULLONG;
  file_space = H5Dget_space(d);
  if (file_space < 0) goto done;
  unsigned long long ids[2048], last = 0;
  for (hsize_t row = 0; row < dims[0]; ) {
    hsize_t start[] = {row, 0};
    hsize_t count[] = {dims[0] - row, 1};
    if (count[0] > 2048) count[0] = 2048;
    memory = H5Screate_simple(1, count, NULL);
    if (memory < 0 ||
        H5Sselect_hyperslab(file_space, H5S_SELECT_SET, start, NULL, count, NULL) < 0 ||
        H5Dread(d, memory_type, memory, file_space, H5P_DEFAULT, ids) < 0) goto done;
    H5Sclose(memory);
    memory = -1;
    for (hsize_t i = 0; i < count[0]; i++, row++) {
      if (ids[i] > LLONG_MAX || (row && ids[i] <= last)) goto done;
      char key[40];
      snprintf(key, sizeof(key), "%s%llu", prefix, ids[i]);
      if (add_frame(h, key, 0)) goto done;
      last = ids[i];
    }
  }
  result = 0;
done:
  if (memory >= 0) H5Sclose(memory);
  if (file_space >= 0) H5Sclose(file_space);
  if (t >= 0) H5Tclose(t);
  H5Dclose(d);
  return result;
}

typedef struct { handle_t *reader; int discover_groups; } frame_scan_t;

static herr_t index_frame(hid_t group, const char *name, const H5L_info_t *link, void *data) {
  frame_scan_t *scan = data;
  handle_t *h = scan->reader;
  int numeric = digits(frame_number(name));
  if (!numeric && !scan->discover_groups) return 0;
  /* Numeric groups can be trajectory containers. Query the object type
   * without opening every coordinate dataset before playback. */
#if H5_VERSION_GE(1, 12, 0)
  H5O_info2_t info;
  if (H5Oget_info_by_name3(group, name, &info, H5O_INFO_BASIC, H5P_DEFAULT) < 0)
#else
  H5O_info_t info;
  if (H5Oget_info_by_name(group, name, &info, H5P_DEFAULT) < 0)
#endif
    return numeric ? error("Cannot inspect a CNDB frame link") : 0;
  if (!h->format.packed && numeric && info.type == H5O_TYPE_DATASET)
    return add_frame(h, name, 0);
  if (!scan->discover_groups || info.type != H5O_TYPE_GROUP) return 0;

  hid_t candidate = H5Gopen2(group, name, H5P_DEFAULT);
  if (candidate < 0) return -1;
  hid_t spatial = h->format.packed ? -1 : H5Gopen2(candidate, "spatial_position", H5P_DEFAULT);
  if (h->format.packed ? !packed_group(candidate) : spatial < 0) {
    H5Gclose(candidate);
    return 0;
  }
  if (h->group >= 0) {
    if (spatial >= 0) H5Gclose(spatial);
    H5Gclose(candidate);
    h->needs_choice = 1;
    return error("Multiple trajectories. Choose one in CNDB Trajectory or set VMDCNDB_TRAJECTORY");
  }
  h->group = candidate;
  h->spatial = spatial;
  return 0;
}

static int collect(handle_t *h, hid_t group, int discover_groups) {
  frame_scan_t scan = {h, discover_groups};
  if (H5Literate(group, H5_INDEX_NAME, H5_ITER_NATIVE, NULL, index_frame, &scan) < 0)
    return -1;
  if (h->nf) qsort(h->frames, (size_t)h->nf, sizeof(frame_t), order);
  return h->nf;
}
static void atom_default(molfile_atom_t *a,int i) {
  memset(a,0,sizeof(*a));strcpy(a->name,"CA");strcpy(a->type,"UN");
  strcpy(a->resname,"ASP");strcpy(a->chain,"A");strcpy(a->segid,"CHR");
  a->resid=i+1;a->mass=1;a->radius=.5f;
}
static const char *labels[]={"A1","A2","B1","B2","B3","B4","NA"};
static int set_type(molfile_atom_t *a,const char *s) {
  while (isspace((unsigned char)*s)) s++;
  size_t n=strlen(s);while(n && isspace((unsigned char)s[n-1]))n--;
  if(n>=sizeof(a->type))return error("Type label exceeds the molfile 15-byte limit");
  memcpy(a->type,s,n);a->type[n]=0;
  if(!n)strcpy(a->type,"UN");
  char *end;errno=0;long code=strtol(a->type,&end,10);
  if(!errno && end!=a->type && !*end && code>=0 && code<=6)strcpy(a->type,labels[code]);
  return 0;
}
static int read_types(handle_t *h) {
  htri_t present = H5Lexists(h->group, "types", H5P_DEFAULT);
  if (present < 0) return error("Cannot inspect the types dataset");
  if (!present) return 0;
  hid_t d=H5Dopen2(h->group,"types",H5P_DEFAULT);if(d<0)return -1;
  hsize_t dims[1];hid_t t=-1,s=-1;int status=-1;
  if(shape(d,1,dims)<0 || dims[0]!=(hsize_t)h->n){error("types must have shape (n_beads,)");goto done;}
  t=H5Dget_type(d);s=H5Dget_space(d);if(t<0 || s<0)goto done;
  H5T_class_t kind=H5Tget_class(t);
  if(kind==H5T_STRING) {
    if(H5Tis_variable_str(t)>0) {
      char **v=calloc((size_t)h->n,sizeof(*v));if(!v)goto done;
      status=H5Dread(d,t,H5S_ALL,H5S_ALL,H5P_DEFAULT,v)<0?-1:0;
      if(!status)for(int i=0;i<h->n;i++)if(set_type(&h->atoms[i],v[i]?v[i]:"UN"))status=-1;
      H5Dvlen_reclaim(t,s,H5P_DEFAULT,v);free(v);
    } else {
      size_t width=H5Tget_size(t);
      if(!width || width>4096){error("Unsupported fixed-string type width");goto done;}
      char *v=calloc((size_t)h->n,width),*one=calloc(width+1,1);
      if(!v || !one){free(v);free(one);goto done;}
      status=H5Dread(d,t,H5S_ALL,H5S_ALL,H5P_DEFAULT,v)<0?-1:0;
      if(!status)for(int i=0;i<h->n;i++){memcpy(one,v+(size_t)i*width,width);one[width]=0;if(set_type(&h->atoms[i],one))status=-1;}
      free(v);free(one);
    }
  } else if(kind==H5T_INTEGER || kind==H5T_FLOAT) {
    double *v=calloc((size_t)h->n,sizeof(*v));if(!v)goto done;
    status=H5Dread(d,H5T_NATIVE_DOUBLE,H5S_ALL,H5S_ALL,H5P_DEFAULT,v)<0?-1:0;
    if(!status)for(int i=0;i<h->n;i++) {
      if(!isfinite(v[i]) || floor(v[i])!=v[i] || fabs(v[i])>9007199254740991.0){status=error("Numeric types must be finite exact integers");break;}
      char label[64];snprintf(label,sizeof(label),"%.0f",v[i]);if(set_type(&h->atoms[i],label))status=-1;
    }
    free(v);
  } else error("Unsupported HDF5 type encoding");
 done:
  if(s>=0)H5Sclose(s);if(t>=0)H5Tclose(t);H5Dclose(d);return status;
}
/* VMD's beta and occupancy fields are floats. Keep the original intervals
 * for genomic tracks, as float32 loses single-base resolution above 2^24. */
static int read_genomic_positions(handle_t *h) {
  const char *name = H5Lexists(h->group, "_ndb_genomic_intervals", H5P_DEFAULT) > 0
      ? "_ndb_genomic_intervals" : "genomic_position";
  htri_t present = H5Lexists(h->group, name, H5P_DEFAULT);
  if (present == 0) return 0;
  if (present < 0) return -1;

  hid_t dataset = H5Dopen2(h->group, name, H5P_DEFAULT);
  if (dataset < 0) return error("Cannot open genomic_position dataset");
  hid_t datatype = H5Dget_type(dataset);
  H5T_class_t kind = datatype >= 0 ? H5Tget_class(datatype) : H5T_NO_CLASS;
  hsize_t dims[2];
  double (*positions)[2] = NULL;
  int exact = 1;
  int result = -1;

  if (shape(dataset, 2, dims) < 0 || dims[0] != (hsize_t)h->n || dims[1] != 2 ||
      (kind != H5T_INTEGER && kind != H5T_FLOAT)) {
    error("genomic_position must be a numeric (n_beads, 2) dataset");
    goto done;
  }
  positions = calloc((size_t)h->n, sizeof(*positions));
  if (!positions ||
      H5Dread(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, positions) < 0) {
    error("Cannot read genomic_position values");
    goto done;
  }
  for (int i = 0; i < h->n; i++) {
    double start = positions[i][0], end = positions[i][1];
    if (!isfinite(start) || !isfinite(end) || fabs(start) > FLT_MAX || fabs(end) > FLT_MAX) {
      error("genomic_position is not representable as finite VMD atom fields");
      goto done;
    }
    h->atoms[i].bfactor = (float)start;
    h->atoms[i].occupancy = (float)end;
    /* Above 2^53-1, conversion from integer HDF5 data may have rounded.
     * An unavailable mapping should not prevent ordinary structure viewing. */
    if (start < 0 || end < 0 || (start == 0 && end == 0) ||
        start >= 0x1p53 || end >= 0x1p53 || trunc(start) != start || trunc(end) != end)
      exact = 0;
  }
  if (exact) {
    h->intervals = positions;
    positions = NULL;
  }
  h->has_genomic_positions = 1;
  result = 0;
done:
  free(positions);
  if (datatype >= 0) H5Tclose(datatype);
  H5Dclose(dataset);
  return result;
}

#ifdef VMDCNDB_STREAM
#include "cndb_binary.inc"

/* Preserve the ordinary HDF5 data path for 4.0 Fast Start and 4.1, but
 * never advertise a user block as an index on its size alone. */
static int check_hybrid_header(hid_t file, const char *path, int remote, int hybrid) {
  unsigned char buf[B5_HEAD];
  hsize_t size;
  if (H5Fget_filesize(file, &size) < 0 || size < 16384 + 8) return -1;
  size_t n = size < sizeof(buf) ? (size_t)size : sizeof(buf);
  if (remote) {
    if (cndb_http_read(file, 0, n, buf)) return -1;
  } else {
    FILE *in = fopen(path, "rb");
    if (!in) return -1;
    size_t got = fread(buf, 1, n, in);
    fclose(in);
    if (got != n) return -1;
  }
  uint32_t len = b5_u32(buf+16);
  if (memcmp(buf, hybrid ? "CNDB41\r\n" : "CNDB4S\r\n", 8) ||
      b5_word(buf+8, 8, 0) != size || !len || len > 16384-24 ||
      memcmp(buf+16384, "\211HDF\r\n\032\n", 8) ||
      crc32(crc32(0, buf+24, len), buf+16384, (uInt)n-16384) != b5_u32(buf+20)) return -1;
  for (size_t i = len+24; i < 16384; i++) if (buf[i]) return -1;
  return 0;
}
#endif

static const char *frame_key(handle_t *h, int row, char label[32]) {
#ifdef VMDCNDB_STREAM
  binary_track *t = h->binary;
  if (t) {
    uint64_t id = t->step ? t->first + t->step*row : b5_word(t->ids + 8*row, 8, 0);
    snprintf(label, 32, "%s%llu", t->prefix, (unsigned long long)id);
    return label;
  }
#endif
  return h->frames[row].key;
}

static int load_coordinates(handle_t *h, int pos, float *coords) {
#ifdef VMDCNDB_STREAM
  if (h->binary) return binary_frame(h, pos, coords);
#endif
  const char *key = h->frames[pos].key;
  if (h->coordinates >= 0) {
    hsize_t start[3] = {(hsize_t)pos, 0, 0}, count[3] = {1, (hsize_t)h->n, 3};
    hid_t selection = H5Dget_space(h->coordinates), memory = H5Screate_simple(2, count + 1, NULL);
    int result = -1;
    if (selection >= 0 && memory >= 0 &&
        H5Sselect_hyperslab(selection, H5S_SELECT_SET, start, NULL, count, NULL) >= 0)
      result = H5Dread(h->coordinates, H5T_NATIVE_FLOAT, memory, selection, H5P_DEFAULT, coords);
    if (selection >= 0) H5Sclose(selection);
    if (memory >= 0) H5Sclose(memory);
    return result;
  }
  hid_t dataset = H5Dopen2(h->spatial, key, H5P_DEFAULT);
  if (dataset < 0) return error("Cannot open coordinate dataset");
  hsize_t dims[2];
  int result = -1;
  if (shape(dataset, 2, dims) == 0 && dims[0] == (hsize_t)h->n && dims[1] == 3)
    result = H5Dread(dataset, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT, coords);
  H5Dclose(dataset);
  if (result < 0)
    fprintf(stderr, "%s: invalid dimensions or read error at frame %s\n", CNDB_READER_NAME, key);
  return result;
}

/* Experimental models can have different observed sites in every frame.
 * VMD requires one fixed topology, so filtering is explicit and limited to
 * the requested snapshot. Keep residue IDs to preserve gaps in the backbone. */
static int select_observed_frame(handle_t *h, const char *key) {
  int index = 0;
  char label[32];
  while (index < h->nf && strcmp(frame_key(h, index, label), key)) index++;
  if (index == h->nf) return error("VMDCNDB_OBSERVED_FRAME must name an existing source frame");
  h->observed_xyz = calloc((size_t)h->n, 3 * sizeof(float));
  if (!h->observed_xyz || load_coordinates(h, index, h->observed_xyz) < 0) return -1;

  int kept = 0;
  for (int i = 0; i < h->n; i++) {
    float *xyz = h->observed_xyz + (size_t)i * 3;
    if (isnan(xyz[0]) && isnan(xyz[1]) && isnan(xyz[2])) continue;
    if (!isfinite(xyz[0]) || !isfinite(xyz[1]) || !isfinite(xyz[2]))
      return error("Only complete NaN triplets can mark missing sites");
    if (kept != i) {
      memcpy(h->observed_xyz + (size_t)kept * 3, xyz, 3 * sizeof(float));
      h->atoms[kept] = h->atoms[i];
      if (h->intervals) memcpy(h->intervals[kept], h->intervals[i], sizeof(*h->intervals));
    }
    kept++;
  }
  if (!kept) return error("No observed sites in the selected CNDB frame");
  fprintf(stderr, "%s: selected frame %s, retained %d of %d sites\n",
          CNDB_READER_NAME, key, kept, h->n);
  h->n = kept;
  h->current = index;
  return 0;
}

static int open_groups(handle_t *h, const char *want) {
  if ((!want || !*want) && h->format.root_table) want = "/";
  if (want && !strcmp(want, "/")) {
    h->group = H5Gopen2(h->file, "/", H5P_DEFAULT);
    if (h->format.packed) return h->group >= 0 && packed_group(h->group) ? 0 : -1;
    h->spatial = H5Gopen2(h->file, "/", H5P_DEFAULT);
    return (h->group < 0 || h->spatial < 0) ? -1 : 0;
  }
  if(want && *want) {
    h->group=H5Gopen2(h->file,want,H5P_DEFAULT);
    if(h->group<0)return error("Requested trajectory group does not exist");
    if (h->format.packed) return packed_group(h->group) ? 0 : error("Missing packed trajectory");
    h->spatial=H5Gopen2(h->group,"spatial_position",H5P_DEFAULT);
    if(h->spatial<0)return error("Requested group lacks spatial_position");
  } else {
    /* Inspect root frames and trajectory groups in one pass. A mixed file
     * requires an explicit choice even if it has only one nested group. */
    int n = collect(h, h->file, 1);
    if (n < 0) return -1;
    int root = h->format.packed ? packed_group(h->file) : n > 0;
    if (root && h->group >= 0) {
      h->needs_choice = 1;
      return error("Set VMDCNDB_TRAJECTORY to / or a named trajectory group");
    }
    if (root) return open_groups(h, "/");
    if (h->group < 0) return error("No CNDB frames or trajectory groups found");
  }
  return (h->group < 0 || (!h->format.packed && h->spatial < 0)) ? -1 : 0;
}

static int packed_structure(handle_t *h) {
  hid_t d = h->coordinates = H5Dopen2(h->group, "coordinates", H5P_DEFAULT);
  if (d < 0) return -1;
  hid_t type = H5Dget_type(d);
  hsize_t dims[3];
  int valid = type >= 0 && H5Tget_class(type) == H5T_FLOAT &&
              (H5Tget_size(type) == 4 || H5Tget_size(type) == 8) &&
              !shape(d, 3, dims) && dims[1] > 0 && dims[1] < INT_MAX && dims[2] == 3;
  if (type >= 0) H5Tclose(type);
  if (valid && !strcmp(h->format.version, "4.0"))
    valid = H5Dget_offset(d) != HADDR_UNDEF;
  if (valid && !strcmp(h->format.version, "4.1")) {
    hid_t props = H5Dget_create_plist(d);
    hsize_t shape[3];
    valid = props >= 0 && H5Pget_layout(props) == H5D_CHUNKED &&
            H5Pget_chunk(props, 3, shape) == 3 && shape[0] == 1 &&
            shape[1] == dims[1] && shape[2] == 3 && H5Pget_nfilters(props) == 2;
    for (unsigned j = 0; valid && j < 2; j++) {
      size_t count = 0;
      valid = H5Pget_filter2(props, j, NULL, &count, NULL, 0, NULL, NULL) ==
              (j == 0 ? H5Z_FILTER_SHUFFLE : H5Z_FILTER_DEFLATE);
    }
    if (props >= 0) H5Pclose(props);
  }
  if (!valid || read_frame_labels(h, dims[0]) < 0)
    return error("Invalid packed coordinates or frame_ids");
  h->n = (int)dims[1];
  return 0;
}

static int classic_structure(handle_t *h) {
  if (H5Lexists(h->group, "_cndb_offsets", H5P_DEFAULT) > 0) {
    h->format.indexed = 1;
    /* Legacy HDF5 link counts require walking an interleaved B-tree. Trust
     * the compact label table unless the published frame count disagrees.
     * H5Dopen by source key still verifies each selected frame. */
    if (!h->nf && read_frame_labels(h, 0) < 0) {
      while (h->nf) free(h->frames[--h->nf].key);
    }
  }
  if(!h->nf && collect(h,h->spatial,0)<=0)return error("No numeric coordinate frames");
  hid_t d=H5Dopen2(h->spatial,h->frames[0].key,H5P_DEFAULT);if(d<0)return -1;
  hsize_t dims[2];int valid=shape(d,2,dims)==0 && dims[1]==3 && dims[0]>0 && dims[0]<INT_MAX;
  H5Dclose(d);if(!valid)return error("Coordinates must have shape (n_beads, 3)");
  h->n=(int)dims[0];
  return 0;
}

static int read_hdf_structure(handle_t *h) {
  if ((h->format.packed ? packed_structure(h) : classic_structure(h)) < 0) return -1;
  h->atoms=calloc((size_t)h->n,sizeof(*h->atoms));if(!h->atoms)return -1;
  for(int i=0;i<h->n;i++)atom_default(&h->atoms[i],i);
  if (read_genomic_positions(h) < 0 || read_types(h) < 0) return -1;
  return 0;
}

#ifdef VMDCNDB_STREAM
static int open_stream_groups(handle_t *h, const char *name, cndb_catalog *catalog);

/* A molfile load has no UI for choosing among multiple trajectories. */
static int single_group(const char *name, void *data) {
  const char **choice = data;
  if (*choice) return -1;
  *choice = name;
  return 0;
}

static int open_url(handle_t *h, const char *path, const char *choice) {
  void *raw = NULL;
  h->file = cndb_http_open(path, &raw);
  if (raw) {
    binary_source *src = NULL;
    if (binary_probe(path, raw, &src) != 1) return -1;
    int rc = binary_select(h, src, choice);
    binary_release(src);
    return rc;
  }
  if (h->file < 0) return error("Unable to open remote CNDB via HTTP Range");
  if (read_format(h->file, &h->format, path, 1) < 0) return -1;
  cndb_catalog *catalog = legacy_catalog(h->file, &h->format);
  if (catalog && (!choice || !*choice)) {
    choice = NULL;
    if (cndb_catalog_names(catalog, single_group, &choice) < 0 || !choice) {
      if (choice) h->needs_choice = 1;
      cndb_catalog_free(catalog);
      return error("Choose a replica and chromosome in CNDB Trajectory or set VMDCNDB_TRAJECTORY");
    }
  }
  int result = open_stream_groups(h, choice, catalog);
  cndb_catalog_free(catalog);
  return result;
}
#endif

static int open_hdf(handle_t *h, const char *path, int remote) {
  const char *choice = getenv("VMDCNDB_TRAJECTORY");
  if (remote) {
#ifdef VMDCNDB_STREAM
    if (open_url(h, path, choice) < 0) return -1;
#else
    return error("HTTP streaming requires the bundled VMD build");
#endif
  } else {
    h->file=H5Fopen(path,H5F_ACC_RDONLY,H5P_DEFAULT);if(h->file<0)return -1;
    if (read_format(h->file, &h->format, path, 0) < 0 || open_groups(h, choice) < 0 ||
        read_hdf_structure(h) < 0) return -1;
  }
  const char *observed = getenv("VMDCNDB_OBSERVED_FRAME");
  if (observed && *observed) return select_observed_frame(h, observed);
  return 0;
}
static int genomic_index(const char *value, long long *index) {
  char *end;
  errno = 0;
  *index = strtoll(value, &end, 10);
  if (errno || end == value) return error("Invalid CHROM genomic position");
  /* Some writers format integral base-pair offsets as decimal strings. */
  if (*end == '.' && end[1] == '0') {
    end++;
    while (*end == '0') end++;
  }
  if (*end) return error("Expected integral CHROM genomic position");
  return 0;
}

static int text_atom(char *line, molfile_atom_t *atom, ndb_site_t *site, float xyz[3]) {
  /* CustomReporter's type width is a minimum. Anchor the packed fields at
   * the chain marker so a longer label cannot merge the residue and x. */
  size_t len = strcspn(line, "\r\n");
  const char *marker = len >= 25 && !strncmp(line, "CHROM  ", 7) && line[15] == ' '
                       ? strstr(line + 18, "      A") : NULL;
  char spaced[120];
  if (marker) {
    size_t width = (size_t)(marker - (line + 16));
    if (width >= sizeof(atom->type)) return error("NDB type label exceeds 15 bytes");
    /* A coordinate wider than 8.3f has no reliable boundary with the
     * preceding integer. Never reinterpret a shifted row as free text. */
    if (len != 89 + width || marker[11] != ' ')
      return error("Invalid fixed-width CHROM length");
    const char *resid = marker + 12;
    if (resid[12] != '.' || resid[20] != '.' || resid[28] != '.' || resid[52] != ' ')
      return error("Invalid fixed-width CHROM fields");
    snprintf(spaced, sizeof(spaced), "%.*s %.4s %.8s %.8s %.8s %.8s %.10s %.10s %.9s",
             (int)width + 23, line, marker + 7, resid, resid + 8, resid + 16,
             resid + 24, resid + 32, resid + 42, resid + 52);
    line = spaced;
  }
  char *cols[12], *save = NULL;
  int n = 0;
  for (char *p = strtok_r(line, " \t\r\n", &save); p; p = strtok_r(NULL, " \t\r\n", &save)) {
    if (n == 12) return error("Too many CHROM columns");
    cols[n++] = p;
  }
  if (marker && n != 12) return error("Missing fixed-width CHROM field");
  if (n < 10) return error("Expected 10, 11 or 12 CHROM columns");
  /* Ten and eleven columns use a single chain field, with an optional score.
   * The twelve-column writer adds a chain ID before the residue number. */
  int x = n == 12 ? 6 : 5;
  const char *chain_id = n == 12 ? cols[4] : "";
  if (strlen(cols[3]) >= sizeof(atom->segid) || strlen(chain_id) >= sizeof(site->chain_id))
    return error("NDB chain label too long");
  strcpy(atom->segid, cols[3]);
  strcpy(site->chain_id, chain_id);
  if (set_type(atom, cols[2])) return -1;

  char *end;
  errno = 0;
  long resid = strtol(cols[x - 1], &end, 10);
  if (errno || *end || resid < INT_MIN || resid > INT_MAX)
    return error("NDB residue index out of range");
  atom->resid = (int)resid;
  for (int k = 0; k < 3; k++) {
    double value = strtod(cols[x + k], &end);
    if (end == cols[x + k] || *end) return error("Invalid CHROM coordinate");
    xyz[k] = (float)value;
  }
  if (genomic_index(cols[x + 3], &site->start) || genomic_index(cols[x + 4], &site->end))
    return -1;
  atom->bfactor = (float)site->start;
  atom->occupancy = (float)site->end;
  return 0;
}
static int text_frame(handle_t *h,off_t pos,float *xyz,int first) {
  if(fseeko(h->text,pos,SEEK_SET))return -1;
  char *line=NULL;size_t cap=0;int i=0,rc=0;
  while(getline(&line,&cap,h->text)>=0) {
    if(strncmp(line,"CHROM",5)!=0) {if(i && (!strncmp(line,"END",3) || !strncmp(line,"MODEL",5)))break;continue;}
    if(i>=h->n){rc=error("NDB frame bead count changed");break;}
    molfile_atom_t a;float v[3];atom_default(&a,i);
    ndb_site_t site;
    if (text_atom(line, &a, &site, v)) {rc=-1;break;}
    if (first) {
      h->atoms[i] = a;
      h->sites[i] = site;
    } else if (strcmp(a.type, h->atoms[i].type) || strcmp(a.segid, h->atoms[i].segid) ||
               a.resid != h->atoms[i].resid || strcmp(site.chain_id, h->sites[i].chain_id) ||
               site.start != h->sites[i].start || site.end != h->sites[i].end) {
      rc = error("NDB topology/type/order changed between models");
      break;
    }
    if(xyz)memcpy(xyz+(size_t)i*3,v,sizeof(v));i++;
  }
  free(line);return rc?rc:(i==h->n?0:error("NDB frame bead count changed"));
}
static int open_text(handle_t *h,const char *path) {
  strcpy(h->format.version, "ndb");
  h->text=fopen(path,"r");if(!h->text)return -1;
  char *line=NULL;size_t cap=0;off_t start=-1;int count=0;char key[128]="1";
  while(1) {
    off_t pos=ftello(h->text);ssize_t got=getline(&line,&cap,h->text);
    int boundary=got<0 || !strncmp(line,"MODEL",5) || !strncmp(line,"END",3);
    if(boundary && count) {
      if(!h->n)h->n=count;
      if(count!=h->n || add_frame(h,key,start)){free(line);return error("Inconsistent NDB models");}
      count=0;start=-1;
    }
    if(got<0)break;
    if(!strncmp(line,"MODEL",5)) {
      char token[128];if(sscanf(line+5,"%127s",token)==1 && digits(token))strcpy(key,token);
      else snprintf(key,sizeof(key),"%d",h->nf+1);
    }
    if(!strncmp(line,"CHROM",5)){if(start<0)start=pos;if(count==INT_MAX){free(line);return -1;}count++;}
  }
  free(line);if(!h->n || !h->nf)return error("No CHROM records found");
  h->atoms=calloc((size_t)h->n,sizeof(*h->atoms));if(!h->atoms)return -1;
  h->sites = calloc((size_t)h->n, sizeof(*h->sites));
  if (!h->sites || text_frame(h, h->frames[0].offset, NULL, 1)) return -1;
  h->has_genomic_positions = 1;
  int chain = 0;
  const char chain_ids[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
  for (int i = 0; i < h->n; i++) {
    if (i && (strcmp(h->atoms[i-1].segid, h->atoms[i].segid) ||
              strcmp(h->sites[i-1].chain_id, h->sites[i].chain_id))) chain++;
    h->atoms[i].chain[0] = chain_ids[chain % (sizeof(chain_ids) - 1)];
  }
  return 0;
}
static int bonds(handle_t *h) {
  h->from=calloc((size_t)h->n,sizeof(int));h->to=calloc((size_t)h->n,sizeof(int));if(!h->from || !h->to)return -1;
  for (int i = 1; i < h->n; i++) {
    const molfile_atom_t *prev = &h->atoms[i-1], *next = &h->atoms[i];
    if (strcmp(prev->chain, next->chain) || strcmp(prev->segid, next->segid) ||
        (long long)next->resid - prev->resid != 1) continue;
    h->from[h->nb]=i;h->to[h->nb++]=i+1;
  }
  return 0;
}
static handle_t *new_reader(void) {
  handle_t *h=calloc(1,sizeof(*h));if(!h)return NULL;
  h->file=h->group=h->spatial=h->coordinates=-1;h->scale=1;
  const char *sc = getenv("VMDCNDB_SCALE");
  if (sc && *sc) {
    char *end;
    h->scale = strtod(sc, &end);
    if (*end || !isfinite(h->scale) || h->scale <= 0) {
      free(h);
      return NULL;
    }
  }
  return h;
}

static void *open_reader(const char *path,const char *type,int *n) {
  handle_t *h = new_reader();
  if (!h) return NULL;
  int remote = !strncmp(path,"https://",8) || !strncmp(path,"http://",7);
  /* Save and restore the host HDF5 error handler rather than disabling it globally. */
  H5E_auto2_t old;void *client;H5Eget_auto2(H5E_DEFAULT,&old,&client);H5Eset_auto2(H5E_DEFAULT,NULL,NULL);
  int rc;
#ifdef VMDCNDB_STREAM
  binary_source *src = NULL;
  int native = remote ? 0 : binary_probe(path, NULL, &src);
  if (native) {
    rc = native < 0 ? -1 : binary_select(h, src, getenv("VMDCNDB_TRAJECTORY"));
    binary_release(src);
    const char *observed = getenv("VMDCNDB_OBSERVED_FRAME");
    if (!rc && observed && *observed) rc = select_observed_frame(h, observed);
  } else
#endif
  rc = (remote || H5Fis_hdf5(path) > 0) ? open_hdf(h, path, remote) : open_text(h, path);
  H5Eset_auto2(H5E_DEFAULT,old,client);
#ifdef VMDCNDB_STREAM
  if (rc && h->needs_choice) queue_trajectory_choice(path);
#endif
  if(rc || bonds(h))goto fail;
  *n=h->n;return h;
 fail:
  close_reader(h);return NULL;
}
static int read_structure(void *p,int *flags,molfile_atom_t *a) {
  handle_t *h=p;*flags=MOLFILE_MASS|MOLFILE_RADIUS|MOLFILE_ATOMICNUMBER;
  if (h->has_genomic_positions) *flags |= MOLFILE_BFACTOR | MOLFILE_OCCUPANCY;
  memcpy(a,h->atoms,(size_t)h->n*sizeof(*a));return MOLFILE_SUCCESS;
}
static int read_bonds(void *p,int *nb,int **from,int **to,float **bo,int **bt,int *nbt,char ***names) {
  handle_t *h=p;*nb=h->nb;*from=h->from;*to=h->to;*bo=NULL;*bt=NULL;*nbt=0;*names=NULL;return MOLFILE_SUCCESS;
}
static int read_frame(void *p,int n,molfile_timestep_t *ts) {
  handle_t *h=p;if(h->failed || h->current>=h->nf)return MOLFILE_EOF;
  if(n!=h->n)return MOLFILE_ERROR;
  int next = h->observed_xyz ? h->nf : h->current + 1;
  if (!ts) {
    h->current = next;
    return MOLFILE_SUCCESS;
  }
  char label[32];
  const char *key = frame_key(h, h->current, label);
  if (h->observed_xyz) {
    memcpy(ts->coords, h->observed_xyz, (size_t)n * 3 * sizeof(float));
  } else if(h->text) {
    if(text_frame(h,h->frames[h->current].offset,ts->coords,0))goto fail;
  } else if (load_coordinates(h, h->current, ts->coords) < 0) goto fail;
  for(size_t i=0;i<(size_t)n*3;i++) {
    ts->coords[i]=(float)(ts->coords[i]*h->scale);
    if (!isfinite(ts->coords[i])) {
      fprintf(stderr, "%s: non-finite coordinate at frame %s, bead %zu. Reading stopped.\n",
              CNDB_READER_NAME, key, i / 3 + 1);
      if (!h->text && isnan(ts->coords[i]))
        fprintf(stderr, "%s: for a single snapshot excluding NaN triplets, set VMDCNDB_OBSERVED_FRAME=%s\n",
                CNDB_READER_NAME, key);
      goto fail;
    }
  }
  /* The key is a simulation label, not necessarily time in ps; do not claim
   * otherwise by assigning it to physical_time. */
  ts->physical_time=0;h->current=next;return MOLFILE_SUCCESS;
 fail:
  h->failed=1;return MOLFILE_ERROR;
}
static void close_reader(void *p) {
  handle_t *h=p;if(!h)return;
#ifdef VMDCNDB_STREAM
  binary_close(h->binary);
#endif
  if (h->frames) {
    for (int i = 0; i < h->nf; i++) free(h->frames[i].key);
    free(h->frames);
  }
  free(h->atoms);free(h->from);free(h->to);free(h->sites);free(h->observed_xyz);
  free(h->intervals);
  if(h->text)fclose(h->text);
  if (h->coordinates >= 0) H5Dclose(h->coordinates);
  if(h->spatial>=0)H5Gclose(h->spatial);if(h->group>=0)H5Gclose(h->group);if(h->file>=0)H5Fclose(h->file);free(h);
}
static molfile_plugin_t plugin;
VMDPLUGIN_API int VMDPLUGIN_init(void) {
  memset(&plugin,0,sizeof(plugin));plugin.abiversion=vmdplugin_ABIVERSION;plugin.type=MOLFILE_PLUGIN_TYPE;
  plugin.name=CNDB_READER_NAME;plugin.prettyname="OpenMiChroM CNDB";
  plugin.author="Diego Barreto Gomes, Angel Mendieta, Vinicius Contessoto";plugin.majorv=0;
  plugin.minorv=CNDB_READER_MINOR;
  plugin.is_reentrant=VMDPLUGIN_THREADUNSAFE;plugin.filename_extension="cndb,ndb";
  plugin.open_file_read=open_reader;plugin.read_structure=read_structure;plugin.read_bonds=read_bonds;
  plugin.read_next_timestep=read_frame;plugin.close_file_read=close_reader;return VMDPLUGIN_SUCCESS;
}
VMDPLUGIN_API int VMDPLUGIN_register(void *v,vmdplugin_register_cb cb){return cb(v,(vmdplugin_t *)&plugin);}
VMDPLUGIN_API int VMDPLUGIN_fini(void){return VMDPLUGIN_SUCCESS;}

#ifdef VMDCNDB_STREAM
/* The Tcl adapter shares the same reader and frame index as the molfile ABI. */
#include "cndb_tcl.inc"
#endif
