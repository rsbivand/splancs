#include <R_ext/RS.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>

/* 2026-12-28 changes to argument lists to accommodate strict prototypes which may be required in the future, https://cran.r-project.org/doc/manuals/r-devel/R-exts.html#Converting-a-package-to-use-registration */

/* .C calls */
/* extern void ptinpoly1(void *, void *, void *, void *, void *, void *, void *, void *); */
extern void ptinpoly1(int *presult, double *xpt, double *ypt, double *xbuf, double *ybuf, int *numpts); /* from cproto -I/home/rsb/topics/R/R462/lib64/R/include -e ptinpoly.c */

/* .Fortran calls by gfortran -fc-prototypes-external */
/*extern void F77_NAME(areapl)(void *, void *, void *, void *);*/
extern void F77_NAME(areapl)(double *xp, double *yp, int *np, double *plar);
/*extern void F77_NAME(inpip)(void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(inpip)(double *xpts, double *ypts, int *npts, double *xpoly, double *ypoly, int *npoly, int *lind);
/*extern void F77_NAME(k12hat)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(k12hat)(double *x1, double *y1, int *n1, double *x2, double *y2, int *n2, double *xp, double *yp, int *np, double *s, int *ns, double *h12, double *h21);
/*extern void F77_NAME(kern3d)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(kern3d)(double *xpts, double *ypts, double *zpts, int *npts, double *xg, int *nx, double *yg, int *ny, double *zg, int *nz, double *hxy, double *hz, double *rkarr);
/*extern void F77_NAME(khvc)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(khvc)(double *x, double *y, int *n, int *n1, int *n2, double *xp, double *yp, int *np, double *s, int *ns, double *Amat, double *Bvec, double *vark1, double *vark12, double *vark2, double *Covmat);
/*extern void F77_NAME(khvmat)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(khvmat)(double *x, double *y, int *n, int *n1, int *n2, double *xp, double *yp, int *np, double *s, int *ns, double *Amat, double *Bvec, double *Covmat);
/*extern void F77_NAME(krnqrt)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(krnqrt)(double *x, double *y, int *n, double *xp, double *yp, int *np, double *h0, double *a1, double *a2, double *b1, double *b2, int *nx, int *ny, double *xgrid, double *ygrid, double *zgrid);
/*extern void F77_NAME(mse2d)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(mse2d)(double *x, double *y, int *n, double *a1, double *a2, double *b1, double *b2, int *nsmse, double *hsmse, double *amse, double *t);
/*extern void F77_NAME(n2dist)(void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(n2dist)(double *x1, double *y1, int *n1pts, double *x2, double *y2, int *n2pts, double *dists, double *neighs);
/*extern void F77_NAME(nndisf)(void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(nndisf)(double *x1, double *y1, int *n1pts, double *x2, double *y2, int *n2pts, double *dists);
/*extern void F77_NAME(nndisg)(void *, void *, void *, void *);*/
extern void F77_NAME(nndisg)(double *pts, int *npts, double *dists, int *neighs);
/*extern void F77_NAME(stkhat)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(stkhat)(double *x1, double *y1, double *t1, int *n1, double *xc, double *yc, int *nc, double *s, int *ns, double *t, int *nt, double *tlow, double *thigh, double *hs, double *ht, double *hst);
/*extern void F77_NAME(stsecal)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(stsecal)(double *x, double *y, int *n, double *xp, double *yp, int *np, double *s, int *ns, double *Smat, double *Svec, double *z, double *tlow, double *tupp, double *t, int *nt, double *Tmat, double *Tvec, int *ilong, double *Covmat);
/*extern void F77_NAME(trblik)(void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(trblik)(int *iflags, double *vars, int *npts, int *nallpars, int *ndvars, int *iwhich, int *ndpars, double *pars, double *dlogl);
/*extern void F77_NAME(tribble)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(tribble)(int *iflags, double *vars, int *npts, int *ndvars, int *ndpars, int *ncovars, int *iwhich, double *pstart, double *pfin, double *steps, double *reqmin, int *icount, int *kcode, double *dlogl);
/*extern void F77_NAME(trykh)(void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *, void *);*/
extern void F77_NAME(trykh)(double *x, double *y, int *n, double *xp, double *yp, int *np, double *s, int *ns, double *hkhat, int *icounts, double *hkhats, int *nptns);

static const R_CMethodDef CEntries[] = {
    {"ptinpoly1", (DL_FUNC) &ptinpoly1, 8},
    {NULL, NULL, 0}
};

static const R_FortranMethodDef FortranEntries[] = {
    {"areapl",  (DL_FUNC) &F77_NAME(areapl),   4},
    {"inpip",   (DL_FUNC) &F77_NAME(inpip),    7},
    {"k12hat",  (DL_FUNC) &F77_NAME(k12hat),  13},
    {"kern3d",  (DL_FUNC) &F77_NAME(kern3d),  13},
    {"khvc",    (DL_FUNC) &F77_NAME(khvc),    16},
    {"khvmat",  (DL_FUNC) &F77_NAME(khvmat),  13},
    {"krnqrt",  (DL_FUNC) &F77_NAME(krnqrt),  16},
    {"mse2d",   (DL_FUNC) &F77_NAME(mse2d),   11},
    {"n2dist",  (DL_FUNC) &F77_NAME(n2dist),   8},
    {"nndisf",  (DL_FUNC) &F77_NAME(nndisf),   7},
    {"nndisg",  (DL_FUNC) &F77_NAME(nndisg),   4},
    {"stkhat",  (DL_FUNC) &F77_NAME(stkhat),  16},
    {"stsecal", (DL_FUNC) &F77_NAME(stsecal), 19},
    {"trblik",  (DL_FUNC) &F77_NAME(trblik),   9},
    {"tribble", (DL_FUNC) &F77_NAME(tribble), 14},
    {"trykh",   (DL_FUNC) &F77_NAME(trykh),   12},
    {NULL, NULL, 0}
};

void R_init_splancs(DllInfo *dll)
{
    R_registerRoutines(dll, CEntries, NULL, FortranEntries, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
