/* The spheretube command accepts RGB triples, independent of VMD's color
 * table. Sample the same uniform cubic B-spline as CustomNewTube. A hidden
 * site still controls the spline, but never owns a visible span. */
static int cndb_triple(Tcl_Interp *interp, Tcl_Obj *obj, double xyz[3]) {
  int n;
  Tcl_Obj **v;
  if (Tcl_ListObjGetElements(interp, obj, &n, &v) != TCL_OK || n != 3) return 0;
  for (int j = 0; j < 3; ++j) {
    if (Tcl_GetDoubleFromObj(interp, v[j], xyz+j) != TCL_OK || !isfinite(xyz[j])) return 0;
  }
  return 1;
}

static int curve_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  (void)data;
  if (objc != 4) {
    Tcl_WrongNumArgs(interp, 1, objv, "coordinates colors samples");
    return TCL_ERROR;
  }
  int n, nc, steps;
  Tcl_Obj **points, **colors;
  if (Tcl_ListObjGetElements(interp, objv[1], &n, &points) != TCL_OK ||
      Tcl_ListObjGetElements(interp, objv[2], &nc, &colors) != TCL_OK ||
      Tcl_GetIntFromObj(interp, objv[3], &steps) != TCL_OK) return TCL_ERROR;
  if (n < 1 || nc != n || steps < 1 || steps > 48 || n > 1000000 / steps)
    return tcl_error(interp, "Invalid curve size or sample count");
  double (*p)[3] = malloc((size_t)n * sizeof(*p));
  if (!p) return tcl_error(interp, "Cannot allocate chromosome curve");
  for (int i = 0; i < n; ++i) {
    double c[3];
    if (!cndb_triple(interp, points[i], p[i]) ||
        (*Tcl_GetString(colors[i]) && !cndb_triple(interp, colors[i], c))) {
      free(p);
      return tcl_error(interp, "Invalid coordinate or color for chromosome curve");
    }
  }
  Tcl_Obj *out[2] = {Tcl_NewListObj(0, NULL), Tcl_NewListObj(0, NULL)};
  /* The first span uses three copies of the starting point. This matches
   * the clamped start and site boundaries in VMD 2.0b1's spline mesh. */
  for (int i = 0; i <= n * steps; ++i) {
    int owner = (i + steps / 2) / steps - 1;
    if (owner < 0) owner = 0;
    if (!*Tcl_GetString(colors[owner])) continue;
    int segment = i / steps - 1;
    double t = (i % steps) / (double)steps, u = 1.0-t;
    double w[4] = {u*u*u, 4.0 - 6.0*t*t + 3.0*t*t*t,
                   4.0 - 6.0*u*u + 3.0*u*u*u, t*t*t};
    double xyz[3] = {0};
    for (int j = 0; j < 4; ++j) {
      int k = segment - 1 + j;
      k = k < 0 ? 0 : k >= n ? n-1 : k;
      for (int a = 0; a < 3; ++a) xyz[a] += w[j]*p[k][a];
    }
    Tcl_Obj *v[3];
    for (int j = 0; j < 3; ++j) v[j] = Tcl_NewDoubleObj(xyz[j]/6.0);
    Tcl_ListObjAppendElement(NULL, out[0], Tcl_NewListObj(3, v));
    Tcl_ListObjAppendElement(NULL, out[1], colors[owner]);
  }
  free(p);
  Tcl_SetObjResult(interp, Tcl_NewListObj(2, out));
  return TCL_OK;
}
