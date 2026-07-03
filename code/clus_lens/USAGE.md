# SIMCT cluster-lens pipeline (glafic port) — Step-by-Step Runbook

This is the operational guide: run it phase by phase, top to bottom. Every phase
lists the command, what to watch, and how to know it finished. Values shown
(paths, counts, parameters) match the current `input_g.py`.

---

## 0. Before you start — environment (DO THIS EVERY SESSION)

The whole pipeline is **Python 2** and needs the `simct` conda env, which also
sets the GSL library path that `glafic` requires.

```bash
conda activate simct
python -c "import sys; print(sys.version)"   # must say 2.7.x
cd ~/softwares/simct/code/clus_lens
```

**If you forget `conda activate simct`** you'll get either a `print` SyntaxError
(that's Python 3 / the `base` env) or a `libgsl.so.25` error from glafic. The
prompt should read `(simct)`, not `(base)`.

**Key paths / settings (from `input_g.py`):**

| Item | Value |
|---|---|
| Input catalog | `../../catalogs/test_clus.txt` (`lenscatalog`) |
| glafic binary | `~/softwares/glafic2/glafic` |
| GSL hook | `~/miniconda3/envs/simct/etc/conda/activate.d/gsl_path.sh` |
| HumVI | `~/softwares/HumVI/HumVI.py` |
| Pixel scale | `pixsc = 0.186` arcsec/pix |
| Zeropoint | `zpt = 30` |
| Workers | `Nproc = 4` (server has 32 cores) |
| Flux limit (g) | `mi_lim_cfht_g = 23.0` |
| Einstein-radius cut | `Reinst_min = 2.0` arcsec |
| Final sample size | `Ncl_lens = 30` |
| BCG bright cut | `magi_upperlim = 15.7` |

To use a **different catalog** (e.g. the full survey, or HSC later), edit the
`lenscatalog=` line in `input_g.py`.

---

## Phase 0 — one-time setup (only if kappa table is missing)

```bash
ls FileFor_Kappa_s_R_s.dat   # if this exists, SKIP this phase
# only if missing:
python mkkappa.py
```

---

## Phase 1 — source counts (parallel, glafic cross-section)

Computes, per cluster, how many background sources are multiply imaged.
Writes per-worker `GALLENSES.0N.txt` and `LENCAT.0N.txt`.

```bash
# clean previous run
rm -f GAL*.txt LEN*.txt LOG*.txt mck1/*
# launch in background with a log
nohup python main.py > run_phase1.log 2>&1 &
echo "launched PID $!"
```

**Monitor** (Ctrl-C the watch to stop watching — it does NOT stop the run):
```bash
watch -n 15 'echo "caustics: $(ls mck1/*_crit.dat 2>/dev/null | wc -l)"; \
  echo "sources: $(cat GALLENSES.*.txt 2>/dev/null | wc -l)"; \
  echo "workers: $(ps aux | grep "[m]ain.py" | grep -v grep | wc -l)"'
```

**Done when:** `workers` → 0 AND `GALLENSES.*.txt` are non-empty.
Expect the log to end with per-worker "Total number of background lensed
galaxies..." lines and a `####` banner.
_Reference run: 187 clusters → 1226 sources, ~25 min at Nproc=4._

---

## Phase 2 — consolidate the per-worker files

```bash
cat GALLENSES.*.txt > all_gal.txt
cat LENCAT.*.txt    > lenscat.txt
sort -n -k1 all_gal.txt -o all_gal.txt
wc -l all_gal.txt lenscat.txt      # both must be non-zero
```

---

## Phase 3 — master lens catalog

```bash
./mkcatalog.py
wc -l intmpar.txt                  # one row per viable lens
head -2 intmpar.txt
```
**Done when:** `intmpar.txt` has rows (reference: 186 lenses).
`mkcatalog.py` prints "Found N lenses".

---

## Phase 4 — render the lensed images (the FITS sims)

The heavy phase: per lens, finds a source and renders 5 bands via glafic
`writeimage` + `readpsf`. Writes `gout/imoutp_{indx}_{gid}_{band}.fits` and
per-worker `fpar_N.txt`.

```bash
rm -f fpar_*.txt gout/imoutp_*.fits gout/gimg_* mckg/*
nohup python main_clus.py > run_phase4.log 2>&1 &
echo "render launched PID $!"
```

**Monitor:**
```bash
watch -n 15 'echo "unique lenses: $(ls gout/imoutp_*.fits 2>/dev/null | \
  sed "s/_[ugriz].fits//" | sort -u | wc -l)"; \
  echo "FITS: $(ls gout/imoutp_*.fits 2>/dev/null | wc -l)"; \
  echo "workers: $(ps aux | grep "[m]ain_clus" | grep -v grep | wc -l)"; \
  echo "fpar rows: $(cat fpar_*.txt 2>/dev/null | wc -l)"'
```

**Normal log messages:**
- `Generating bkg gal ... inp files` — working
- `No source with 2nd brightest image above mlim= 23.0 for lens id: N` — that
  lens was correctly rejected by the flux cut (NOT an error)
- `Saving all the lens+source properties` — a worker finished its batch
- ends with `####` banner

**Done when:** `workers` → 0 AND `fpar_*.txt` populated.
`fpar` stays 0 until a worker finishes its whole batch — that's normal buffering.
_Reference run: 160 rendered + 26 flux-cut = 186; 800 FITS; 160 fpar rows._

**Quick sanity on one image:**
```bash
python -c "
import astropy.io.fits as pf, numpy as np
d=pf.open('gout/imoutp_009_74206_i.fits')[0].data
print 'shape',d.shape,'max',d.max(),'sum',d.sum(),'peak',np.unravel_index(d.argmax(),d.shape)"
```
A real lens: peak OFF-center, flux spread over many pixels (an arc), positive sum.

---

## Phase 5 — Einstein-radius filter → final catalog

Runs glafic `calcein2` (circular-averaged κ̄=1 radius, all lens components,
centered on BCG) per accepted lens, keeps θ_E > `Reinst_min`, random-selects
`Ncl_lens`.

```bash
python getimpos_glafic.py
```

**Prints three counts:**
- `accepted lenses in fpar: 160`
- `lenses with theta_E > 2.0 arcsec: 129`
- `final selected lenses -> finalpar.txt: 30`

**Outputs:**
- `finalpar.txt` — final selected sample (`Ncl_lens` rows)
- `finalpar0.txt` — all lenses passing the θ_E cut

> **NOTE (scientific caveat):** `calcein2` gives a *circular-averaged* Einstein
> radius, which runs **smaller** than the actual arc radius for elliptical /
> multi-member lenses. The cut value `Reinst_min=2.0` is kept identical to the
> original SIMCT, but it is applied to a *different quantity* than the original
> (which used image separations). The selected sample therefore differs from the
> lensmodel-era sample by design. Revisit this threshold for HSC.

---

## Phase 6 — HumVI color images (optional visualization)

Makes gri color PNGs of the final lenses. NOTE: sims are **arcs only on black**
(no foreground galaxy — that comes at injection into real survey data), so the
composite shows the lensed source in color on a dark background.

**Single lens** (e.g. the quad 74206, indx 009):
```bash
python ~/softwares/HumVI/HumVI.py -s 0.4,0.6,1.7 -z 0.0 -p 1.7,0.09 \
  -o gout/color_74206.png \
  gout/imoutp_009_74206_i.fits \
  gout/imoutp_009_74206_r.fits \
  gout/imoutp_009_74206_g.fits
```

**All final lenses** (reads `finalpar.txt`):
```bash
mkdir -p gout/color
while read line; do
  gid=$(echo $line | awk '{print $1}')
  indx=$(echo $line | awk '{print $5}')
  i="gout/imoutp_${indx}_${gid}_i.fits"
  r="gout/imoutp_${indx}_${gid}_r.fits"
  g="gout/imoutp_${indx}_${gid}_g.fits"
  if [ -f "$i" ] && [ -f "$r" ] && [ -f "$g" ]; then
    python ~/softwares/HumVI/HumVI.py -s 0.4,0.6,1.7 -z 0.0 -p 1.7,0.09 \
      -o gout/color/color_${gid}.png "$i" "$r" "$g" 2>/dev/null
  fi
done < finalpar.txt
ls gout/color/*.png | wc -l
```
`-s i,r,g` scales and `-p` softening are starting values; tune if arcs look too
faint/bright (sims are noiseless, unlike survey data).

---

## Output locations (where to look for results)

| Output | Location |
|---|---|
| Per-band sims | `gout/imoutp_{indx}_{gid}_{band}.fits` (5 per lens) |
| Parameter catalog | `fpar_0.txt` … `fpar_3.txt` |
| Lenses passing θ_E cut | `finalpar0.txt` |
| **Final selected sample** | **`finalpar.txt`** |
| Color images | `gout/color/color_{gid}.png` |
| Cross-section intermediates | `mck1/` |
| Source-finding intermediates | `mckg/` |

**`fpar` / `finalpar` columns (0-indexed):**
`0`gid `1`ra `2`dec `3`field `4`indx `5`zlens `6-10`lens ugriz
`11`ell `12`ell_pa `13`srcx `14`srcy `15-19`source ugriz `20`zsrc
`21`smag(2nd bright) `22`imno `23`ell_s `24`ell_pa_s `25`reff_s

---

## Full run, start to finish (copy-paste block)

```bash
conda activate simct
cd ~/softwares/simct/code/clus_lens

# Phase 1
rm -f GAL*.txt LEN*.txt LOG*.txt mck1/*
nohup python main.py > run_phase1.log 2>&1 &
# ...wait until workers=0 and GALLENSES non-empty...

# Phase 2 + 3
cat GALLENSES.*.txt > all_gal.txt
cat LENCAT.*.txt    > lenscat.txt
sort -n -k1 all_gal.txt -o all_gal.txt
./mkcatalog.py

# Phase 4
rm -f fpar_*.txt gout/imoutp_*.fits gout/gimg_* mckg/*
nohup python main_clus.py > run_phase4.log 2>&1 &
# ...wait until workers=0 and fpar populated...

# Phase 5
python getimpos_glafic.py

# Phase 6 (optional)
# see the batch loop above
```

---

## Troubleshooting quick reference

| Symptom | Cause / Fix |
|---|---|
| `SyntaxError: Missing parentheses in call to 'print'` | Wrong env — `conda activate simct` |
| `libgsl.so.25` error from glafic | Wrong env (GSL hook only in `simct`) |
| `Wrong number of columns` on a `_crit.dat` | ragged glafic output; handled by `_robust_crit()` — if it recurs, that file is corrupt, re-run that lens |
| `fpar` stays 0 while images grow | normal — workers flush `fpar` only when their whole batch finishes |
| `Empty filename: None` from render | a band's glafic run failed; check `gout/gimg_*_{band}.log` |
| PSF error `pixel number must be odd` | use `gout/psfcfh_{band}_odd.fits` (already the default) |
| Render/Phase 1 "stuck" | probably just slow — check `mck1`/`gout` file timestamps are recent |

To change scale: set `Nproc` in `input_g.py` (≤ free cores; check `nproc` and
`uptime`). To change catalog: set `lenscatalog` in `input_g.py`.
