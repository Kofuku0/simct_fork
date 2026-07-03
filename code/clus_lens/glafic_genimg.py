## glafic-based lensed-image renderer (replaces lensmodel SBmap2+convolve1 in genimg_gg)
import os, numpy as np
try:
    import astropy.io.fits as pyfits
except ImportError:
    import pyfits
from input_g import *
import glafic_csarea as gca
GLAFIC = gca.GLAFIC

def genimg_gg_glafic(kappa1, rs_arcsec, zl, zs, gposx_as, gposy_as, sigma, ell, ell_pa,
                     su, sg, sr, si, sz, srcx, srcy, ell_s, ell_pa_s, reff_s,
                     zpt, gid, indxno, tag, psf_dir="gout",
                     npix=201, halfsize=None):
    """Render the lensed background source in all 5 bands, PSF-convolved, to FITS.
       positions/sizes in arcsec; magnitudes -> flux via 10**(-0.4*(mag-zpt))."""
    band=['u','g','r','i','z']; mags=[su,sg,sr,si,sz]
    Dd=cc.Daofz(zl)
    M200c=gca._kappa1_to_M200c(kappa1, rs_arcsec, zl, zs, Dd)
    sig=np.atleast_1d(sigma);gx=np.atleast_1d(gposx_as);gy=np.atleast_1d(gposy_as)
    el=np.atleast_1d(ell);pa=np.atleast_1d(ell_pa); nmem=sig.size
    if halfsize is None: halfsize = (npix//2)*pixsc     # match SIMCT 201px @ pixsc
    outpaths=[]
    for kk in range(5):
        flux=10.0**(-0.4*(mags[kk]-zpt))
        pfx="gout/gimg_%s_%s"%(tag,band[kk])
        inp=pfx+".input"
        with open(inp,"w") as f:
            f.write("omega %f\nlambda %f\nweos %f\nhubble %f\n"%(p.Om0,1-p.Om0-p.Omk,p.w0,p.hval))
            f.write("prefix %s\n"%pfx)
            f.write("xmin %f\nymin %f\nxmax %f\nymax %f\n"%(-halfsize,-halfsize,halfsize,halfsize))
            f.write("pix_ext %f\npix_poi 2.0\nmaxlev 5\n"%pixsc)
            f.write("nfw_users 1\nflag_hodensity 2\nhodensity 200.0\nflag_extnorm 1\n")
            f.write("startup %d 1 0\n"%(1+nmem))
            f.write("lens nfw %.6f %.6e 0 0 0 0 %.6f 0\n"%(zl, M200c, rs_arcsec))
            for m in range(nmem):
                f.write("lens sie %.6f %.4f %.6f %.6f %.6f %.6f 0 0\n"%(zl,sig[m],gx[m],gy[m],el[m],pa[m]))
            ## extend sersic zs ftot x y e pa re n   (n=0.5, de Vauc-ish per SIMCT)
            f.write("extend sersic %.6f %.6e %.6f %.6f %.6f %.6f %.6f 0.5\n"%(
                zs, flux, srcx, srcy, ell_s, ell_pa_s, reff_s))
            f.write("end_startup\nstart_command\n")
            psf="%s/psfcfh_%s_odd.fits"%(psf_dir,band[kk])
            f.write("readpsf %s\n"%psf)
            f.write("writeimage 0.0 0.0\nquit\n")
        os.system("%s %s > %s.log 2>&1"%(GLAFIC, inp, pfx))

        img="%s_image.fits"%pfx
        if not os.path.exists(img):
            outpaths.append(None); continue
        hd=pyfits.open(img); data=hd[0].data; hd.close()
        ## writeimage cube: last plane = all extended sources combined
        plane = data[-1] if (data.ndim==3) else data
        outname="gout/imoutp_%s_%d_%s.fits"%(indxno,gid,band[kk])
        pyfits.writeto(outname, plane, overwrite=True)
        outpaths.append(outname)
    return outpaths
