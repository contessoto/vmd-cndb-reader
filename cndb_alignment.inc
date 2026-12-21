/* Equal-mass chromosome sites. Minimize squared distances with Horn's
 * unit quaternion (proper rotations only); no external linear algebra ABI.
 * Jacobi diagonalization selects the largest algebraic eigenvalue even
 * for 180-degree rotations and planar constellations. */
enum { ALIGN_RAW, ALIGN_CENTER, ALIGN_RMSD };

static int alignment_mode(Tcl_Interp *interp, Tcl_Obj *obj, int *mode) {
  static const char *const names[] = {"Original", "Center of mass", "RMSD", NULL};
  return Tcl_GetIndexFromObj(interp, obj, names, "alignment", TCL_EXACT, mode);
}

static int optimal_rotation(double s[3][3], double rot[3][3]) {
  double xx=s[0][0], xy=s[0][1], xz=s[0][2];
  double yx=s[1][0], yy=s[1][1], yz=s[1][2];
  double zx=s[2][0], zy=s[2][1], zz=s[2][2];
  double a[4][4] = {
    {xx+yy+zz, yz-zy, zx-xz, xy-yx},
    {yz-zy, xx-yy-zz, xy+yx, zx+xz},
    {zx-xz, xy+yx, yy-xx-zz, yz+zy},
    {xy-yx, zx+xz, yz+zy, zz-xx-yy}
  };
  double v[4][4] = {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
  for (int step = 0; step < 80; ++step) {
    int p = 0, q = 1;
    double scale = 0;
    for (int i = 0; i < 4; i++) {
      scale += fabs(a[i][i]);
      for (int j = i+1; j < 4; j++)
        if (fabs(a[i][j]) > fabs(a[p][q])) { p = i; q = j; }
    }
    if (fabs(a[p][q]) <= DBL_EPSILON * scale) break;
    double theta = 0.5 * atan2(2*a[p][q], a[q][q]-a[p][p]);
    double c = cos(theta), t = sin(theta);
    for (int i = 0; i < 4; i++) {
      double x = a[i][p], y = a[i][q];
      a[i][p] = c*x - t*y;
      a[i][q] = t*x + c*y;
      x = v[i][p]; y = v[i][q];
      v[i][p] = c*x - t*y;
      v[i][q] = t*x + c*y;
    }
    for (int i = 0; i < 4; i++) {
      double x = a[p][i], y = a[q][i];
      a[p][i] = c*x - t*y;
      a[q][i] = t*x + c*y;
    }
    a[p][q] = a[q][p] = 0;
  }
  int best = 0;
  for (int i = 1; i < 4; i++) if (a[i][i] > a[best][best]) best = i;
  for (int i = 0; i < 4; i++)
    if (i != best && a[best][best]-a[i][i] <= 1e-12*fabs(a[best][best])) return 0;
  double w=v[0][best], x=v[1][best], y=v[2][best], z=v[3][best];
  rot[0][0]=1-2*(y*y+z*z); rot[0][1]=2*(x*y-z*w); rot[0][2]=2*(x*z+y*w);
  rot[1][0]=2*(x*y+z*w); rot[1][1]=1-2*(x*x+z*z); rot[1][2]=2*(y*z-x*w);
  rot[2][0]=2*(x*z-y*w); rot[2][1]=2*(y*z+x*w); rot[2][2]=1-2*(x*x+y*y);
  return 1;
}

/* Prefer common observations for the fit. Apply the rigid motion to every
 * observed site, including those absent in the reference. */
static int align_xyz(Tcl_Interp *interp, int mode, float *xyz, const float *ref, size_t size) {
  double src[3]={0}, dst[3]={0}, rot[3][3]={{1,0,0},{0,1,0},{0,0,1}};
  int common=0, seen=0;
  for (size_t i=0; i<size; i+=3) {
    if (isnan(xyz[i])) continue;
    seen++;
    if (isnan(ref[i])) continue;
    for (int k=0; k<3; k++) {src[k]+=xyz[i+k]; dst[k]+=ref[i+k];}
    common++;
  }
  if (!seen) return TCL_OK;
  if (common) {
    for (int k=0; k<3; k++) {src[k]/=common; dst[k]/=common;}
  } else {
    /* Disjoint masks still define two centroids, but no RMSD rotation. */
    if (mode != ALIGN_CENTER)
      return tcl_error(interp, "No sites shared with the reference frame. Try Center of mass or choose another reference.");
    int refseen=0;
    for (size_t i=0; i<size; i+=3) {
      if (!isnan(xyz[i])) {
        for (int k=0; k<3; k++) src[k]+=xyz[i+k];
      }
      if (!isnan(ref[i])) {
        for (int k=0; k<3; k++) dst[k]+=ref[i+k];
        refseen++;
      }
    }
    if (!refseen) return tcl_error(interp, "Empty reference. Choose a frame with observed sites.");
    for (int k=0; k<3; k++) {src[k]/=seen; dst[k]/=refseen;}
  }
  if (mode == ALIGN_RMSD) {
    double s[3][3]={{0}};
    for (size_t i=0; i<size; i+=3) {
      if (isnan(xyz[i]) || isnan(ref[i])) continue;
      for (int j=0; j<3; j++) for (int k=0; k<3; k++)
        s[j][k] += (xyz[i+j]-src[j])*(ref[i+k]-dst[k]);
    }
    if (common<3 || !optimal_rotation(s,rot))
      return tcl_error(interp, "RMSD needs at least three noncollinear common sites and a unique fit. Try Center of mass.");
  }
  for (size_t i=0; i<size; i+=3) {
    if (isnan(xyz[i])) continue;
    double d[3];
    for (int j=0; j<3; j++) d[j]=xyz[i+j]-src[j];
    for (int k=0; k<3; k++) {
      double value=dst[k]+rot[k][0]*d[0]+rot[k][1]*d[1]+rot[k][2]*d[2];
      if (!isfinite(value) || fabs(value)>FLT_MAX)
        return tcl_error(interp, "Invalid aligned coordinates");
      xyz[i+k]=(float)value;
    }
  }
  return TCL_OK;
}

/* Resident VMD coordinates from gettimestep are native float32 triples.
 * Do not modify the input Tcl byte arrays, even when they are shared. */
static int align_cmd(ClientData data, Tcl_Interp *interp, int objc, Tcl_Obj *const objv[]) {
  if (objc != 4) return tcl_error(interp, "Expected alignment, coordinates, reference");
  int mode, n, nr;
  if (alignment_mode(interp,objv[1],&mode)!=TCL_OK) return TCL_ERROR;
  const unsigned char *raw=Tcl_GetByteArrayFromObj(objv[2],&n);
  const unsigned char *target=Tcl_GetByteArrayFromObj(objv[3],&nr);
  if (n<=0 || n!=nr || n%(3*sizeof(float)))
    return tcl_error(interp, "Mismatched VMD coordinate buffers");
  float *xyz=malloc(n), *ref=malloc(n);
  if (!xyz || !ref) {
    free(xyz); free(ref);
    return tcl_error(interp, "Cannot allocate alignment buffers");
  }
  memcpy(xyz,raw,n); memcpy(ref,target,n);
  int rc=TCL_OK;
  for (size_t i=0; i<n/sizeof(float); i++)
    if (!isfinite(xyz[i]) || !isfinite(ref[i])) {
      rc=tcl_error(interp, "Resident alignment requires finite coordinates");
      break;
    }
  if (rc==TCL_OK && mode!=ALIGN_RAW) rc=align_xyz(interp,mode,xyz,ref,n/sizeof(float));
  if (rc==TCL_OK) Tcl_SetObjResult(interp,Tcl_NewByteArrayObj((unsigned char *)xyz,n));
  free(xyz); free(ref);
  return rc;
}
