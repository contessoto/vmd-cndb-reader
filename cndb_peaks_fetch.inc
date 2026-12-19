/* Fetch public ENCODE peak objects or the fixed NDB catalog. This transport never
 * follows redirects, writes to disk or expands the compressed payload. */
#include <curl/curl.h>

typedef struct {
  unsigned char *bytes;
  size_t capacity, used;
} peak_response;

static size_t peak_write(char *src, size_t size, size_t count, void *data) {
  peak_response *out = data;
  if (!size || count > (out->capacity - out->used) / size) return 0;
  size_t n = size * count;
  memcpy(out->bytes + out->used, src, n);
  out->used += n;
  return n;
}

static int peakdata_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  (void)data;
  int catalog = data != NULL;
  const char *url = "https://ndb.rice.edu/visual-preview/api/catalog";
  long expected = 2 * 1024 * 1024;
  if (catalog) {
    if (objc != 1) return tcl_error(interp, "Expected _ndbcatalog without arguments");
  } else {
    if (objc != 3) {
      Tcl_WrongNumArgs(interp, 1, objv, "url expected_bytes");
      return TCL_ERROR;
    }
    int length;
    url = Tcl_GetStringFromObj(objv[1], &length);
    static const char pattern[] =
        "^https://encode-public[.]s3[.]amazonaws[.]com/"
        "[0-9]{4}/(0[1-9]|1[0-2])/(0[1-9]|[12][0-9]|3[01])/"
        "[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}/"
        "ENCFF[0-9]{3}[A-Z]{3}[.]bed[.]gz$";
    if (length > 128 || memchr(url, 0, (size_t)length) ||
        Tcl_RegExpMatch(interp, url, pattern) != 1)
      return tcl_error(interp, "Expected a direct HTTPS URL for a public ENCODE BED.gz file");

    const char *number = Tcl_GetStringFromObj(objv[2], &length);
    if (length < 1 || length > 7 || strspn(number, "0123456789") != (size_t)length)
      return tcl_error(interp, "Expected a decimal ENCODE file size up to 8 MiB");
    expected = strtol(number, NULL, 10);
    if (expected < 18 || expected > 8 * 1024 * 1024)
      return tcl_error(interp, "ENCODE gzip size must be between 18 bytes and 8 MiB");

  }

  if (curl_global_init(CURL_GLOBAL_DEFAULT) != CURLE_OK)
    return tcl_error(interp, "Cannot initialize ENCODE transport");
  CURL *curl = curl_easy_init();
  if (!curl) {
    curl_global_cleanup();
    return tcl_error(interp, "Cannot initialize ENCODE request");
  }

  Tcl_Obj *payload = Tcl_NewByteArrayObj(NULL, (int)expected);
  Tcl_IncrRefCount(payload);
  peak_response out = {Tcl_GetByteArrayFromObj(payload, NULL), (size_t)expected, 0};
  long status = 0;
  int result = TCL_ERROR;
  CURLcode rc;
#define PEAK_SET(key, val) do { rc = curl_easy_setopt(curl, key, val); if (rc) goto done; } while (0)
  PEAK_SET(CURLOPT_URL, url);
#if LIBCURL_VERSION_NUM >= 0x075500
  PEAK_SET(CURLOPT_PROTOCOLS_STR, "https");
#else
  PEAK_SET(CURLOPT_PROTOCOLS, (long)CURLPROTO_HTTPS);
#endif
  PEAK_SET(CURLOPT_FOLLOWLOCATION, 0L);
  PEAK_SET(CURLOPT_SSL_VERIFYPEER, 1L);
  PEAK_SET(CURLOPT_SSL_VERIFYHOST, 2L);
  PEAK_SET(CURLOPT_NOSIGNAL, 1L);
  PEAK_SET(CURLOPT_CONNECTTIMEOUT, 5L);
  PEAK_SET(CURLOPT_TIMEOUT, 20L);
  PEAK_SET(CURLOPT_HTTP_CONTENT_DECODING, 0L);
  PEAK_SET(CURLOPT_MAXFILESIZE_LARGE, (curl_off_t)expected);
  PEAK_SET(CURLOPT_WRITEFUNCTION, peak_write);
  PEAK_SET(CURLOPT_WRITEDATA, &out);
#undef PEAK_SET
  rc = curl_easy_perform(curl);
  if (rc) goto done;
  rc = curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &status);
  if (rc) goto done;
  if (status != 200) {
    Tcl_SetObjResult(interp, Tcl_ObjPrintf("%s returned HTTP %ld", catalog ? "NDB" : "ENCODE", status));
  } else if (catalog) {
    Tcl_SetObjResult(interp, Tcl_NewStringObj((const char *)out.bytes, (int)out.used));
    result = TCL_OK;
  } else if (out.used != out.capacity) {
    tcl_error(interp, "ENCODE response size differs from the expected file size");
  } else if (memcmp(out.bytes, "\x1f\x8b\x08", 3) || (out.bytes[3] & 0xe0)) {
    tcl_error(interp, "ENCODE response lacks a valid gzip header");
  } else {
    Tcl_SetObjResult(interp, payload);
    result = TCL_OK;
  }
done:
  if (rc) Tcl_SetObjResult(interp, Tcl_ObjPrintf("%s request failed: %s", catalog ? "NDB" : "ENCODE", curl_easy_strerror(rc)));
  Tcl_DecrRefCount(payload);
  curl_easy_cleanup(curl);
  curl_global_cleanup();
  return result;
}
