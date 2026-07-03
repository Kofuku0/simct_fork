# SIMCT cluster-lens pipeline — glafic port

Forward-simulation of strong gravitational lensing by galaxy clusters, producing
FITS images of lensed arcs for injection into survey imaging (Space Warps–style
citizen-science lens finding). This is a port of the original SIMCT cluster-lens
code (by Anupreeta More) from the retired `lensmodel`/`gravlens` engine to
**Masamune Oguri's `glafic2`**.

## Why this port exists

The original pipeline drove `lensmodel` (a 32-bit 2004 binary of `gravlens`).
On the current 64-bit RHEL8 kernel that binary crashes in its Triangle-mesh
routine, and the `gravlens` source is closed, so it cannot be recompiled. The
fix was to replace the lensing engine with **`glafic2`** (open source, actively
maintained, native FITS-PSF support). All three `lensmodel` entry points were
re-implemented against glafic and validated against analytic identities and the
original outputs.

## What it does (physics)

Each cluster is modelled as an **NFW halo** (dark matter) plus **SIE member
galaxies** (from the input catalog), lensing **background Sérsic sources**. The
pipeline:

1. counts multiply-imaged background sources per cluster (lensing cross-section),
2. selects one source per viable lens,
3. renders the lensed images in 5 bands (ugriz), PSF-convolved,
4. filters to strong cluster-scale lenses by Einstein radius,
5. (optionally) makes color composites.

The sims contain **arcs only** — the foreground cluster light is *not* rendered,
because these arcs are injected into real survey cutouts that already contain the
foreground galaxies.

## Requirements

- **conda env `simct`** — Python 2.7 (the pipeline is Python 2).
- **glafic2** at `~/softwares/glafic2/glafic` (v2.1.11 used here).
- **GSL 2.6** — glafic needs `libgsl.so.25`. Provided via a conda activation
  hook (see Setup).
- **astropy** (or `pyfits`), numpy, scipy.
- **HumVI** (optional, for color images) at `~/softwares/HumVI/`.

## Setup

### GSL path hook (critical)

glafic links against GSL 2.6 (`libgsl.so.25`). The system default GSL differs, so
a conda activation hook prepends the right path **only inside the `simct` env**:

```bash
# file: ~/miniconda3/envs/simct/etc/conda/activate.d/gsl_path.sh
export LD_LIBRARY_PATH=/mnt/csoft/libraries_rhl-7.4/gsl-2.6/lib:$LD_LIBRARY_PATH
```

This is why you **must** `conda activate simct` before running anything — it
loads both Python 2 and the correct GSL. Running in `base` gives `print`
SyntaxErrors or `libgsl` errors.

### PSFs

glafic requires **odd-sized** PSF FITS. The original 50×50 CFHTLS PSFs were
trimmed to 49×49 and renormalized, saved as `gout/psfcfh_{band}_odd.fits`
(the renderer uses these automatically).

## Pipeline overview

```
mkkappa.py       -> NFW kappa/r_s lookup table (one-time)
main.py          -> Phase 1: source counts   [glafic cross-section]
mkcatalog.py     -> Phase 3: master lens catalog (intmpar.txt)
main_clus.py     -> Phase 4: render lensed images [glafic writeimage+readpsf]
getimpos_glafic.py -> Phase 5: Einstein-radius filter [glafic calcein2]
HumVI            -> Phase 6: color composites (optional)
```

**See `USAGE.md` for the full step-by-step runbook with commands and monitoring.**

## The glafic modules (what replaced lensmodel)

| Module | Replaces | glafic commands used |
|---|---|---|
| `glafic_csarea.py` | lensmodel `plotcrit` cross-section | `writecrit` + per-loop shoelace area |
| `glafic_srcpos.py` | lensmodel `findimg` source finding | `writecrit` + `findimg` |
| `glafic_genimg.py` | lensmodel `SBmap2`+`convolve1` rendering | `writeimage` + `readpsf` |
| `getimpos_glafic.py` | lensmodel-log Einstein-radius filter | `calcein2` |

`genimg.py` is patched so `init_crosssect` calls `glafic_csarea`; `main_clus.py`
is rewired to call `glafic_srcpos` / `glafic_genimg`. Originals are preserved
(`genimg.py.lensmodel_bak`, `BACKUP_glafic_port_YYYYMMDD/`).

## Key conventions (glafic)

- Positions/radii in **arcsec**; SIMCT internal in **pixels** → multiply by
  `pixsc=0.186` at the glafic boundary.
- Masses in **h⁻¹M_⊙**. `flag_hodensity 2` + `hodensity 200` → M = M200c.
- `nfw_users 1` → NFW `p[7]` is r_s in arcsec.
- `flag_extnorm 1` → Sérsic `p[2]` is total flux (matches SIMCT's
  `10^(-0.4(mag-zpt))`).
- Cosmology (`input_g.py`): Ωm=0.26, ΩΛ=0.74, h=0.72, w=−1.

## Validation summary

| Check | Result |
|---|---|
| Distances / Σ_crit vs `aum` cosmology | ratio 1.0004 |
| SIE σ → θ_E | 1.398049″ vs analytic 1.39804864″ (exact) |
| NFW via r_s | 0.018% |
| (κ_s, r_s) ↔ (M200c, c) converter | round-trips exactly |
| Render flux (image sum vs source flux × μ) | 3% |
| Full test run | 187 clusters → 160 rendered → 129 pass θ_E cut → 30 final |

## Honest notes / open calibration items

These do **not** block making sims; they matter for matching published
statistics or moving to HSC:

1. **Einstein-radius definition changed.** Phase 5 uses glafic `calcein2`
   (circular-averaged κ̄=1), not the original's image-separation estimate. The
   `Reinst_min=2.0` threshold is kept, but applied to a different quantity, so the
   final sample differs from the lensmodel era by design. Revisit for HSC.
2. **Source sampling bias.** `glafic_srcpos` samples near caustic vertices to get
   a usable hit rate; this biases slightly toward high magnification vs SIMCT's
   flat-in-box sampling. Calibrate against reference outputs.
3. **`boost_csect_gal` normalization** — verify the cross-section normalization
   against A. More's reference `all_gal.txt`.
4. **Absolute flux scale** of the render — spot-checked to 3%; confirm against
   reference for photometric work.
5. **PSF pixel scale** — confirm the CFHTLS PSF was sampled at 0.186″/px so the
   native convolution preserves the correct seeing.

## HSC transition (future track)

Separate effort: CAMIRA S23B cluster catalog, HSC source catalog,
`pixsc → 0.168`, bands `grizy`, per-patch PSFs. The glafic engine and phase
structure carry over unchanged; the catalog readers and PSF handling need
updating.

## Credits

Original SIMCT: Anupreeta More. glafic: Masamune Oguri
(https://github.com/oguri/glafic2). Port to glafic: [your name], IUCAA.
