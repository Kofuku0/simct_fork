#!/usr/bin/env python
## glafic-native Phase 5: Einstein-radius filter using calcein theta_E.
## Reads fpar (accepted lenses) + lenscat (halo+members), runs glafic calcein
## per lens, keeps theta_E > Reinst_min, random-selects Ncl_lens -> finalpar.txt
import os, numpy as np
from input_g import *
import glafic_csarea as gca
GLAFIC = gca.GLAFIC

def theta_E_glafic(gid, zl, zs, lc):
    """Run glafic calcein for lens `gid` at source redshift zs; return theta_E [arcsec]."""
    sel = lc['gid']==gid
    if sel.sum()==0: return 0.0
    kappa1 = lc['kappa1'][sel][0]
    rs_pix = lc['rscale'][sel][0]
    rs_arcsec = rs_pix*pixsc
    gx = lc['gposx'][sel]*pixsc; gy = lc['gposy'][sel]*pixsc
    sig= lc['sig'][sel]; el=lc['ell'][sel]; pa=lc['ellpa'][sel]
    Dd = cc.Daofz(zl)
    M200c = gca._kappa1_to_M200c(kappa1, rs_arcsec, zl, zs, Dd)
    nmem = sig.size
    tag="ein_%d"%int(gid)
    inp="mck1/%s.input"%tag
    with open(inp,"w") as f:
        f.write("omega %f\nlambda %f\nweos %f\nhubble %f\n"%(p.Om0,1-p.Om0-p.Omk,p.w0,p.hval))
        f.write("prefix mck1/%s\n"%tag)
        f.write("xmin -150\nymin -150\nxmax 150\nymax 150\n")
        f.write("pix_ext 0.2\npix_poi 2.0\nmaxlev 5\n")
        f.write("nfw_users 1\nflag_hodensity 2\nhodensity 200.0\n")
        f.write("startup %d 0 0\n"%(1+nmem))
        f.write("lens nfw %.6f %.6e 0 0 0 0 %.6f 0\n"%(zl,M200c,rs_arcsec))
        for k in range(nmem):
            f.write("lens sie %.6f %.4f %.6f %.6f %.6f %.6f 0 0\n"%(zl,sig[k],gx[k],gy[k],el[k],pa[k]))
        f.write("end_startup\nstart_command\ncalcein2 %.4f 0.0 0.0 0\nquit\n"%zs)
    os.system("%s %s > mck1/%s.log 2>&1"%(GLAFIC,inp,tag))
    ef="mck1/%s_ein2.dat"%tag
    if not os.path.exists(ef) or os.path.getsize(ef)==0: return 0.0
    ## calcein writes one row per lens component: zs id theta_E M(<thetaE)
    ## the TOTAL system Einstein radius ~ the largest component (the halo). Take max.
    try:
        d=np.loadtxt(ef)
        d=np.atleast_1d(d).ravel()
        ## calcein2 row: zs id x y theta_E M(<theta_E) -> theta_E is col index 4
        return float(d[4])
    except:
        return 0.0

def main():
    # load lenscat (halo + members)
    mid,gid,kappa1,rscale,gposx,gposy,zds,sig,ell,ellpa = np.loadtxt("lenscat.txt",unpack=True)
    lc = dict(gid=gid,kappa1=kappa1,rscale=rscale,gposx=gposx,gposy=gposy,sig=sig,ell=ell,ellpa=ellpa)

    # load all fpar (accepted lenses); keep full lines to rewrite finalpar
    import glob
    lines=[]
    for fn in sorted(glob.glob("fpar_*.txt")):
        for ln in open(fn):
            if ln.strip(): lines.append(ln.rstrip("\n"))
    print "accepted lenses in fpar:", len(lines)

    keep=[]
    for ln in lines:
        v=ln.split()
        g=float(v[0]); zl=float(v[5]); zs=float(v[20])
        tE=theta_E_glafic(g,zl,zs,lc)
        if tE>Reinst_min:
            keep.append((ln,tE))
    print "lenses with theta_E > %.1f arcsec: %d"%(Reinst_min,len(keep))

    # write full filtered set
    with open("finalpar0.txt","w") as f:
        for ln,tE in keep: f.write(ln+"\n")

    # random selection of Ncl_lens, excluding BCG brighter than magi_upperlim (col 9 = lens i-band)
    np.random.seed(7238)
    order=np.random.permutation(len(keep))
    written=0
    with open("finalpar.txt","w") as f:
        for idx in order:
            ln,tE=keep[idx]; v=ln.split()
            magi=float(v[9])
            if magi<magi_upperlim:   # too bright (saturated) -> skip
                continue
            f.write(ln+"\n"); written+=1
            if written==Ncl_lens: break
    print "final selected lenses -> finalpar.txt:", written

if __name__=="__main__":
    main()
