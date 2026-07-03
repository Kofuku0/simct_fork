## glafic-based source-position / image finder (replaces lensmodel findimg in srcpos)
import os, numpy as np
from math import log, pi
from scipy.optimize import brentq
from input_g import *
import glafic_csarea as gca   # reuse M200c converter + glafic path

GLAFIC = gca.GLAFIC

def _write_lens_block(f, zl, M200c, rs_arcsec, sig, gx, gy, el, pa, npoint):
    nmem = len(np.atleast_1d(sig))
    f.write("omega %f\nlambda %f\nweos %f\nhubble %f\n"%(p.Om0,1-p.Om0-p.Omk,p.w0,p.hval))
    f.write("xmin -150\nymin -150\nxmax 150\nymax 150\n")
    f.write("pix_ext 0.2\npix_poi 2.0\nmaxlev 5\n")
    f.write("nfw_users 1\nflag_hodensity 2\nhodensity 200.0\n")
    f.write("startup %d 0 %d\n"%(1+nmem, npoint))
    f.write("lens nfw %.6f %.6e 0 0 0 0 %.6f 0\n"%(zl, M200c, rs_arcsec))
    s=np.atleast_1d(sig);gx=np.atleast_1d(gx);gy=np.atleast_1d(gy)
    el=np.atleast_1d(el);pa=np.atleast_1d(pa)
    for k in range(nmem):
        f.write("lens sie %.6f %.4f %.6f %.6f %.6f %.6f 0 0\n"%(zl,s[k],gx[k],gy[k],el[k],pa[k]))

def _parse_point_dat(path):
    ## returns list of (xs, ys, [(x,y,mag,td),...]) per source
    out=[]
    with open(path) as fh:
        lines=[ln.split() for ln in fh if ln.strip()]
    i=0
    while i < len(lines):
        hdr=lines[i]
        if len(hdr)<4: break
        nimg=int(float(hdr[0])); xs=float(hdr[2]); ys=float(hdr[3]); i+=1
        imgs=[]
        for _ in range(nimg):
            if i>=len(lines): break
            r=lines[i]; imgs.append((float(r[0]),float(r[1]),float(r[2]),float(r[3]))); i+=1
        out.append((xs,ys,imgs))
    return out


def _caustic_points(zl, M200c, rs_arcsec, sig, gx, gy, el, pa, zs, tag):
    import os
    inp="mckg/gspcc_%s.input"%tag
    with open(inp,"w") as f:
        f.write("prefix mckg/gspcc_%s\n"%tag)
        _write_lens_block(f, zl, M200c, rs_arcsec, sig, gx, gy, el, pa, 0)
        f.write("end_startup\nstart_command\nwritecrit %.4f\nquit\n"%zs)
    os.system("%s %s > mckg/gspcc_%s.log 2>&1"%(GLAFIC, inp, tag))
    cf="mckg/gspcc_%s_crit.dat"%tag
    if not os.path.exists(cf) or os.path.getsize(cf)==0:
        return None
    d=gca._robust_crit(cf)
    if d is None: return None
    xs=np.concatenate([d[:,2],d[:,6]]); ys=np.concatenate([d[:,3],d[:,7]])
    return xs, ys

def srcpos_glafic(kappa1, rs_arcsec, zl, zs, gposx_as, gposy_as, sigma,
                  ell, ell_pa, ntrial, tag, caustic_halfbox=None):
    """Scatter ntrial point sources, solve all images in glafic, return per-source
       (xs, ys, nimg, second_brightest_flux_factor, total_mag)."""
    Dd = cc.Daofz(zl)
    M200c = gca._kappa1_to_M200c(kappa1, rs_arcsec, zl, zs, Dd)

    ## sample sources NEAR caustic vertices (each member + central caustic),
    ## since multiply-imaged sources live just inside the caustic curves.
    cpts=_caustic_points(zl, M200c, rs_arcsec, sigma, gposx_as, gposy_as, ell, ell_pa, zs, tag)
    if cpts is None:
        return []
    cx,cy=cpts
    ## typical caustic scale to set the jitter (median nearest structure ~ a few arcsec)
    jit=max(0.5, 0.15*np.median(np.hypot(cx-cx.mean(), cy-cy.mean())))
    idx=np.random.randint(0, cx.size, ntrial)
    xs_t=cx[idx]+np.random.uniform(-jit,jit,ntrial)
    ys_t=cy[idx]+np.random.uniform(-jit,jit,ntrial)

    inp="mckg/gsp_%s.input"%tag
    with open(inp,"w") as f:
        f.write("prefix mckg/gsp_%s\n"%tag)
        _write_lens_block(f, zl, M200c, rs_arcsec, sigma, gposx_as, gposy_as,
                          ell, ell_pa, ntrial)
        for j in range(ntrial):
            f.write("point %.6f %.6f %.6f\n"%(zs, xs_t[j], ys_t[j]))
        f.write("end_startup\nstart_command\nfindimg\nquit\n")
    os.system("%s %s > mckg/gsp_%s.log 2>&1"%(GLAFIC, inp, tag))

    pf="mckg/gsp_%s_point.dat"%tag
    if not os.path.exists(pf) or os.path.getsize(pf)==0:
        return []
    parsed=_parse_point_dat(pf)
    res=[]
    for xs,ys,imgs in parsed:
        nimg=len(imgs)
        if nimg<2: continue
        mags=sorted([abs(im[2]) for im in imgs], reverse=True)
        second=mags[1]; total=sum(mags)
        res.append((xs,ys,nimg,second,total))
    return res


## ---- adapter matching main_clus.py's per-lens call ----
def srcpos_forlens(kappa1_unscaled, rscale_pix, zl, zs_list,
                   gposx_pix, gposy_pix, sigma, ell, ell_pa, gid, num, ntrial_each=100):
    """Drop-in for old gn.srcpos. Loops candidate sources (each own zs),
       returns arrays (srcx, srcy, smag2nd, summag, imno) indexed like the old code.
       Positions/rscale arrive in PIXELS (as main_clus.py has them)."""
    rs_arcsec = rscale_pix * pixsc
    gpx_as = np.atleast_1d(gposx_pix) * pixsc
    gpy_as = np.atleast_1d(gposy_pix) * pixsc
    zs_list = np.atleast_1d(zs_list)
    n = zs_list.size
    srcx=np.zeros(n); srcy=np.zeros(n); smag=np.zeros(n); summ=np.zeros(n); imno=np.zeros(n,dtype=int)
    for j in range(n):
        tag = "%d_%d_%d" % (int(gid), num, j)
        res = srcpos_glafic(kappa1_unscaled, rs_arcsec, zl, zs_list[j],
                            gpx_as, gpy_as, sigma, ell, ell_pa, ntrial_each, tag)
        res = [r for r in res if r[2] >= 2]
        if not res:
            continue                       # no multiply-imaged source found
        # pick one at random, mimic old behavior (first valid / random)
        pick = res[np.random.randint(0, len(res))]
        sx, sy, nimg, second, total = pick
        srcx[j]=sx; srcy[j]=sy; smag[j]=second; summ[j]=total; imno[j]=nimg
    return srcx, srcy, smag, summ, imno
