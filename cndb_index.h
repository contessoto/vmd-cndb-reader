#ifndef VMD_CNDB_INDEX_H
#define VMD_CNDB_INDEX_H

#include <hdf5.h>

typedef struct cndb_catalog cndb_catalog;
typedef int (*cndb_visit)(const char *name, void *ctx);

/* Returns NULL when no supported embedded index is available. Keys are
 * borrowed for the duration of the callback. Use "/" for root frames. */
cndb_catalog *cndb_catalog_load(hid_t file);
void cndb_catalog_free(cndb_catalog *cat);
int cndb_catalog_names(cndb_catalog *cat, cndb_visit visit, void *ctx);
int cndb_catalog_matches(const cndb_catalog *cat, const char *name, hid_t group, hid_t spatial);
int cndb_catalog_frames(cndb_catalog *cat, const char *trajectory, cndb_visit visit, void *ctx);

#endif
