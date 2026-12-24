#ifndef VMD_CNDB_HTTP_H
#define VMD_CNDB_HTTP_H

#include <stddef.h>
#include <hdf5.h>

/* Close the returned read-only handle with H5Fclose. Raw reads and HDF5
 * operations share the same transfer counters, connection and block cache. */
hid_t cndb_http_open(const char *url);
/* Return an allocated direct URL for known public share links. */
char *cndb_download_url(const char *url);
int cndb_http_stats(hid_t file, unsigned long long *requests,
                    unsigned long long *bytes, unsigned long long *size);
int cndb_http_read(hid_t file, unsigned long long offset, size_t length, void *data);

int cndb_calu_recovery(hid_t file);
void *cndb_signal_open(const char *url, unsigned long long size);
int cndb_signal_read(void *handle, unsigned long long offset, size_t length, void *dest);
void cndb_signal_close(void *handle);
#endif
