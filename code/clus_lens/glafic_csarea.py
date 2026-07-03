
def _robust_crit(cf):
    rows=[]
    for ln in open(cf):
        pp=ln.split()
        if len(pp)>=8:
            try: rows.append([float(x) for x in pp[:8]])
            except: pass
    if not rows: return None
    return np.array(rows)
## glafic-based cross-section helper (replacement for lensmodel plotcrit)
import os, numpy as np
from math import log, pi
from scipy.optimize import brentq
from input_g import *

GLAFIC = os.path.expanduser("~/softwares/glafic2/glafic")
_RHOCRIT0 = 3.0*100.0**2/(8.0*pi*gee)

def _deltac(c):
    return (200.0/3.0)*c**3/(log(1+c)-c/(1+c))

def _kappa1_to_M200c(kappa1, rs_arcsec, zl, zs, Dd):
    Ds, Dls = cc.Daofz(zs), cc.Daofzlh(zl, zs)
    kappa_s = kappa1*(Ds/Dls)
    Sig_cr  = cspd**2/(4*pi*gee)*Ds/(Dd*Dls)
    rs_phys = (rs_arcsec/206264.8)*Dd
    rho_s   = kappa_s*Sig_cr/rs_phys
    rho_cz  = _RHOCRIT0*cc.Eofz(zl)**2
    c200 = brentq(lambda c: _deltac(c)-rho_s/rho_cz, 0.05, 200.0)
    return (4./3.)*pi*200.*rho_cz*(c200*rs_phys)**3

def _caustic_area_arcsec2(xs, ys):
    ## Per-loop enclosed area. glafic writecrit emits the caustic as line
    ## segments; trace connected loops and sum each loop's shoelace area.
    ## This sums the true lensable area of all member + central caustics,
    ## not a single envelope around them.
    import numpy as np
    seg = np.column_stack([xs, ys])           # endpoints, paired rows
    # xs,ys were built as [seg1_pts ; seg2_pts]; rebuild segment pairs
    n = seg.shape[0]//2
    p1 = seg[:n]; p2 = seg[n:]
    used = np.zeros(n, bool)
    total = 0.0
    TOL = 1e-3
    for s in range(n):
        if used[s]:
            continue
        loop = [p1[s].copy(), p2[s].copy()]
        used[s] = True
        cur = p2[s]
        grew = True
        while grew:
            grew = False
            for t in range(n):
                if used[t]:
                    continue
                if np.hypot(*(p1[t]-cur)) < TOL:
                    loop.append(p2[t].copy()); cur = p2[t]; used[t]=True; grew=True; break
                if np.hypot(*(p2[t]-cur)) < TOL:
                    loop.append(p1[t].copy()); cur = p1[t]; used[t]=True; grew=True; break
        L = np.array(loop)
        if L.shape[0] >= 3:
            x=L[:,0]; y=L[:,1]
            total += 0.5*abs(np.dot(x,np.roll(y,1))-np.dot(y,np.roll(x,1)))
    return total

def getcsarea_glafic(kappa1, rs_arcsec, zl, zs, gposx_as, gposy_as,
                     sigma, ell, ell_pa, tag):
    Dd = cc.Daofz(zl)
    M200c = _kappa1_to_M200c(kappa1, rs_arcsec, zl, zs, Dd)
    sig = np.atleast_1d(sigma); gx = np.atleast_1d(gposx_as); gy = np.atleast_1d(gposy_as)
    el  = np.atleast_1d(ell);   pa = np.atleast_1d(ell_pa)
    nmem = sig.size
    inp = "mck1/gcs_%s.input" % tag
    with open(inp, "w") as f:
        f.write("omega %f\nlambda %f\nweos %f\nhubble %f\n" % (p.Om0, 1-p.Om0-p.Omk, p.w0, p.hval))
        f.write("prefix mck1/gcs_%s\n" % tag)
        f.write("xmin -150\nymin -150\nxmax 150\nymax 150\n")
        f.write("pix_ext 0.2\npix_poi 2.0\nmaxlev 5\n")
        f.write("nfw_users 1\nflag_hodensity 2\nhodensity 200.0\n")
        f.write("startup %d 0 0\n" % (1+nmem))
        f.write("lens nfw %.6f %.6e 0 0 0 0 %.6f 0\n" % (zl, M200c, rs_arcsec))
        for k in range(nmem):
            f.write("lens sie %.6f %.4f %.6f %.6f %.6f %.6f 0 0\n" % (
                zl, sig[k], gx[k], gy[k], el[k], pa[k]))
        f.write("end_startup\nstart_command\nwritecrit %.4f\nquit\n" % zs)
    os.system("%s %s > mck1/gcs_%s.log 2>&1" % (GLAFIC, inp, tag))
    cf = "mck1/gcs_%s_crit.dat" % tag
    if (not os.path.exists(cf)) or os.path.getsize(cf) == 0:
        return 0.0
    d = _robust_crit(cf)
    if d is None:
        return 0.0
    xs = np.concatenate([d[:,2], d[:,6]]); ys = np.concatenate([d[:,3], d[:,7]])
    return _caustic_area_arcsec2(xs, ys) * (1.0/206264.8)**2
