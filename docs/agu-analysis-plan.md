# AGU draft analysis plan

*Written 2026-11-23. The draft is due the week of 2026-11-30.*

**Inputs:**
- island run `df81889aa38eecef`, with 3 m gap objects (ADR 009);
- covariates per gap (M6, `gap_covariates.py`);
- the C-CAP forest mask, keeping gaps with forest fraction ≥ 0.5 (ADR 007);
- the area denominators in `runs/canopy/area/<id>/areas.csv`.

## Decisions (user, 2026-11-23)

- **"Largest" objects** are gaps with a footprint of **≥ 25 ha** (the M3 window size).
  The size fits are reported with and without them (ADR 009 *Outcome*).
- **Strata** group the Holdridge zones into four:
  - dry: Subtropical Dry;
  - moist: Subtropical Moist;
  - wet: Subtropical Wet and Rain;
  - montane: Lower Montane Wet and Rain.
- **The size variable** is `footprint_area_m2`, with volume as a backup.
- **QC-FAIL units are kept.** Their failures are all DTM / height-above-ground; C2C
  doesn't use the DTM.
- **Total gap area** is reported at both **2 m** (the extent product, ADR 009 rule 1)
  and **3 m** (the gap objects).
- **Gradients in step 4** are elevation, rainfall, slope and pre-storm canopy height.
  Rugosity is left out.

## Steps

0. **Analysis table** (`python/agu_table.py`).
   - Join the gaps to their covariates and keep `forest_ccap_frac` ≥ 0.5.
   - Add stratum, tile, `is_largest`, `main_pair_flagged` and `touches_coverage_edge`.
   - Writes `runs/canopy/island/<run>/analysis/gaps_<T>m.csv`.
1. **Total gap area** at 2 and 3 m.
   - Gap area = Σ footprint × C-CAP forest fraction.
   - Gap fraction = gap area ÷ C-CAP forest covered by both flights (`forest_ccap_ha`).
   - Island-wide and per stratum. The 2 m figure needs `gapcov` run at 2 m first.
2. **Size-distribution models** (`scripts/07_agu_fits.R`, which reuses `06_compare_fits.R`'s models).
   - One island-wide xmin (KS).
   - Candidates: power law, cutoff, log-normal, Weibull, exponential and piecewise.
   - Report ΔAIC, Akaike weights, log-likelihood gain per gap and Vuong tests, and plot
     the CCDF with each fit; with and without the gaps ≥ 25 ha.
3. **α by stratum.** A power law above the island xmin (held fixed), with a block
   bootstrap over 1 km tiles (200 replicates).
4. **α along gradients.** Five bins of equal count for each gradient; α per bin as in step 3.
5. **Figures:**
   - total gap area;
   - the CCDF with the fits;
   - α by stratum;
   - α along the gradients.

   One backup sensitivity excludes the gaps touching a coverage edge.

**Not in the draft:** spatial regression, the seeded split, the test between flights at
pair borders, and the recovery period.

## Status (2026-11-23)

- **Steps 0 and 1 at 3 m are done.** Outputs: `analysis/gaps_3m.csv` and `analysis/gap_area.csv`.
- **Step 1 at 2 m is done** (2026-11-23). The gap fraction of the C-CAP forest covered
  by both flights is 44.5% at 2 m (17,328 ha) and 26.9% at 3 m (10,487 ha).
  - Wet: 51.3% at 2 m, 31.9% at 3 m.
  - Moist: 44.0% and 26.6%.
  - Montane: 35.1% and 17.0%.
  - Dry: 14.0% and 7.1%.
- **Steps 2–4 are done** with `scripts/07_agu_fits.R` (200-replicate tile bootstrap, about
  1 min). Outputs are in `analysis/fits/`.
- **The island xmin is 311 m²,** so the fits describe only the 39,386 largest of the
  1,550,280 gaps in forest (2.5%).

## xmin (user, 2026-11-24)

The KS estimate (311 m²) keeps only 2.5% of gaps. The size distribution bends, so the KS
distance keeps falling as xmin rises and the method moves into the far tail. Following the
user's choice, the fits were rerun at fixed xmin = 10 and 5 m², set by resolution
(`AGU_XMIN=… Rscript scripts/07_agu_fits.R`, outputs in `fits/xmin_<v>/`). A scan of α by
stratum and gradient over xmin = 5–311 m² was added as a sensitivity check
(`scripts/08_xmin_sensitivity.R`, outputs in `fits/xmin_sensitivity/`).

- **Best model:** lognormal at both 5 and 10 m². The power law is far behind
  (ΔAIC 48,712 at 5 m², 15,962 at 10 m²). Without gaps touching a coverage edge, Weibull
  is best at 10 m² and lognormal at 5 m².
- **α (tile bootstrap 95%),** xmin 10 / 5 m²:
  - all: 1.797 / 1.706;
  - dry: 1.852 / 1.731;
  - moist: 1.779 / 1.690;
  - wet: 1.802 / 1.714;
  - montane: 1.897 / 1.756.
- **The order holds at every xmin** (montane and dry steepest; moist and wet together),
  but the spread shrinks at low xmin.
- **Gradients at 10 m²:**
  - α is highest under the shortest canopy (2.01);
  - it is U-shaped with slope;
  - it rises weakly with elevation (1.77 → 1.83) and in the wettest quintile.
- **Local exponent of the lognormal,** α(x) = 1 + (ln x − μ)/σ², island-wide:
  - α(100 m²) = 1.81 at both xmin values;
  - α(10) ≈ 1.5 and α(1,000) ≈ 2.1–2.2.

  α(x) is a candidate α-like comparison when the lognormal fits best (not yet computed
  per stratum).

## α against gap fraction (user question, 2026-11-24)

Is α just a function of gap fraction? `scripts/09_alpha_vs_gapfrac.R` (needs
`agu_table.py tiles`) answers this with units of a 1 km tile × stratum (≥ 20 ha of C-CAP
forest covered, ≥ 100 gaps ≥ xmin). Outputs are in `fits/gapfrac_xmin_<v>/`.

- **Gap fraction explains most of the variation in α between units:**
  - R² is 0.43 for gap fraction alone, 0.14 for stratum alone and 0.51 for both
    (xmin 10 m²);
  - at xmin 5 m² the same R² are 0.38, 0.08 and 0.44.
- **α falls as gap fraction rises up to about 30%,** then levels off and rises slightly.
- **At matched gap fraction, dry, moist and wet are within about 0.03 of each other.** Dry's
  higher island-wide α reflects its low gap fraction (median 5% per unit, against about
  25% for moist and wet).
- **Montane stays steeper below 30% gap fraction,** by +0.10 (xmin 10, regression effect
  against dry) and by 0.06–0.15 in the matched bins. It converges at 30–40%.
- **Caveats:**
  - there are only 23 dry and 42 montane units;
  - dry has no units above 20% gap fraction;
  - the units are spatially autocorrelated, so the regression p-values are too small.

## New covariates (user, 2026-11-30)

`gap_covariates.py` version 2 adds two things to every gap:
- **Hurricane Maria peak gust,** in m/s, as `maria_gust_mean_ms` and `maria_gust_max_ms`.
  The source is NIST (Mudd et al. 2024): a 3-s gust with topographic speedup. The raster is
  in mph and is converted at ×0.44704.
- **The Helmer formation name** (`helmer`), next to the existing `helmer_code`. The name needs
  `PuertoRico_class_list_cloudf2class.txt` in `interim/covariates/helmer_formations/`.

Tiles from version 1 count as not done, so the per-tile and combine jobs rerun them:
`bash /workdir/cr657/m3/run_gapcov_v2.sh submit 3`, then `… table 3`.
`agu_table.py` then carries the new columns into `analysis/gaps_3m.csv`.

## Forest area by Helmer formation (2026-11-30)

`area.py` now also writes `areas_by_helmer.csv`; it was rerun as job 817401, and its
Holdridge totals are unchanged (C-CAP forest covered: 38,958 ha).
`agu_table.py helmer` writes `analysis/gap_area_helmer.csv`.

- **The four largest forest formations** cover 22,565 ha (58%) of the covered C-CAP forest:
  - Seasonal Evergreen and Evergreen Forest: 14,878 ha;
  - Seasonal Evergreen and Semi-Deciduous Forest on Karst: 3,334 ha;
  - Sierra Palm, Transitional and Tall Cloud Forest: 3,177 ha;
  - Semi-Deciduous and Drought Deciduous Forest on Karst: 1,513 ha.
- **About 11,000 ha of C-CAP 2010 forest is non-forest in Helmer c. 2000:**
  - pasture: 6,485 + 133 ha;
  - urban: 2,448 + 293 ha;
  - sun coffee and woody agriculture: 1,050 ha.

  Likely causes are forest regrowth between 2000 and 2010, and the two maps' differing
  classes and resolution.
- **Caveat on gap fractions:** each gap's area is assigned to its modal Helmer class, while
  forest area is counted per column. Small classes next to large gaps can therefore exceed
  100% (Pterocarpus Swamp: 38 ha of forest, 1.9 at 3 m). Gap fractions per class need the
  per-column split if they are used.

## Gap fraction against Maria peak gust (2026-11-30)

Method:
- `agu_table.py gust` takes the NIST modelled gust, averaged over each 1 km tile's C-CAP
  forest on a 10 m grid (m/s).
- `scripts/10_gapfrac_vs_gust.R` compares that with the tile's gap fraction: 753 tiles
  with ≥ 20 ha of forest covered. Outputs are in `fits/gust/`.

Results:
- **Weak positive relationship overall.** Spearman ρ is 0.21 at 2 m and 0.27 at 3 m.
  Gust alone gives R² 0.05–0.06.
- **Forest-weighted gap fraction rises with gust decile** (gust 38 → 65 m/s):
  34% → 69% at 2 m, 20% → 34% at 3 m.
- **By stratum:**
  - moist is strongest (ρ 0.39 at 2 m, 0.52 at 3 m);
  - dry is about 0.3;
  - wet is about 0;
  - montane is negative (−0.40 and −0.30).
- **Montane and the highest-gust tiles** are ridge-top palm, elfin and cloud forest. The canopy
  there is short, so a 2–3 m drop is a larger share of it, and less of it can fall. Short
  canopy height may confound the relationship.
- **The loess curves above about 70 m/s rest on few tiles.**

## α along gradients at matched gap fraction (user, 2026-11-30)

`scripts/11_alpha_gradient_gapfrac.R` (xmin 10 m², outputs in `fits/gradient_gapfrac_xmin_10/`)
bins gaps by gradient quintile (07's breaks; gust added, plus an all-units baseline) within bins of the gap fraction of their tile ×
stratum unit, and fits α per cell with a 95% tile bootstrap.

- **Canopy height holds at every gap fraction.** α runs from about 2.02 under the shortest
  canopy (~10 m) to 1.68–1.73 at ~19 m, and up again in the tallest quintile; this range of
  about 0.3 is the same as without matching.
- **The slope U-shape holds at every gap fraction:** 1.85–1.90 at both ends against
  1.71–1.73 at 26°.
- **Elevation and rainfall flatten** within bins above 10% gap fraction (within ±0.05). Their
  weak island-wide trends are partly the gap-fraction effect; the wettest quintile stays a
  little steeper.
- **Maria peak gust (added 2026-11-30;** the gap's footprint mean of the NIST peak gust). α is
  flat across gust quintiles (1.79–1.80 from 36 to 55 m/s, all units) and rises only in the
  windiest quintile (1.83 at ~63 m/s). Within gap-fraction bins above 20% it stays within
  1.76–1.80. The rise in the windiest quintile appears mainly in the low-damage bins
  (0–20%), which are likely the short ridge-top montane forests: canopy height rather than wind.
  Gust adds ΔR² 0.05 over gap fraction in the unit regression, like canopy height.
- **Gap fraction shifts every curve:** the 0–10% bin sits 0.1–0.2 above the others, which
  are close to each other above 20%.
- A unit-level regression (unit α ~ gap fraction + unit median of one gradient) shows
  smaller gradient effects (ΔR² 0.02–0.09), because unit medians average out the variation
  within units; the matched bins are the better read.

## Size of each gap against its environment (user, 2026-11-30)

`scripts/12_gap_size_vs_covariates.R` (846,773 gaps ≥ 10 m², outputs in
`fits/gap_level_xmin_10/`) compares each gap's area with its own covariate values.

- **Place explains little of single-gap size:** R² 0.035 for all covariates together
  (0.038 with unit gap fraction). Canopy height carries most of it (drop-one ΔR² 0.022),
  then slope (0.008); the others are under 0.002. Spearman ρ is under 0.06 island-wide.
- **The tail is where the signal is.** The share of gaps ≥ 1,000 m² rises from 0.1% under
  7 m canopy to 2.7% at 20 m, then falls to 0.7% over 29 m canopy; it peaks at 2% on 20–30°
  slopes and falls to 0.1% above 45°; it rises with unit gap fraction (0.1% → 2%). It falls
  slightly with elevation (1.8% → 0.8%) and is flat with gust.
- Median gap size barely moves (20–29 m²) along any covariate.
- **Caveat:** covariates are gap footprint means, so a large gap's values are pulled toward
  the local mean, and extremes are left to small gaps partly for that reason alone.

## Gap fraction by forest type and environment (user, 2026-12-01)

Gap fraction along a gradient needs the forest area in each bin, not just the gaps.
`python/forest_bins.py` (new workflow stages `fbins` per tile and `fbinsjoin`) samples every
covered C-CAP forest 1 m column for:
- elevation, slope and canopy height from its pair's 2017 G-LiHT rasters;
- PRISM rainfall and maximum temperature;
- Maria peak gust;
- Holdridge stratum and Helmer code.

It flags each column as gap at 2 m and 3 m. `scripts/13_gapfrac_env.R` then writes
`fits/gapfrac_env/`:
- gap fraction by stratum and by Helmer formation, per column, so the old modal-class
  problem (Pterocarpus at 190%) goes away;
- gap fraction along each variable, in 20 bins of equal forest area;
- per-unit R² values, a joint model and drop-one losses.

Run with `bash /workdir/cr657/m3/run_fbins.sh submit`, then `… figures`.
- **The per-tile 2 m gap fractions from `agu_table.py tiles` are unreliable.** They assign a
  whole gap object to its centroid tile, and at 2 m the objects span many tiles. One tile
  is 33% by that method and 54% by columns. The 2 m half of the gap-fraction-vs-gust
  comparison (`10_gapfrac_vs_gust.R`) should be redone from `unit_env.csv`. At 3 m the two
  methods agree within about 1 point.

### Results (fbins job 817402 + 819223, 2026-12-01)

The covered C-CAP forest totals 38,958 ha, the same as area.py.
- **Island gap fraction:** 43.1% at 2 m and 26.4% at 3 m.
- **By stratum, 2 m / 3 m:**
  - dry: 13.8% / 7.0%;
  - moist: 42.7% / 26.4%;
  - wet: 49.4% / 30.8%;
  - montane: 35.9% / 17.1%.
- **By Helmer formation (per column):**
  - Seasonal Evergreen and Evergreen Forest, on karst and off it: 51–52% / 33%;
  - the two cloud-forest classes: 41% / 21%;
  - the drought-deciduous and serpentine classes: 8–25% / 4–15%.
- **Canopy height is the strongest variable.** At 3 m, gap fraction rises from about 0 under
  2 m canopy, to 26% at 14 m, to 58% at 28 m. For tile units, R² is 0.42 at 3 m and 0.56 at
  2 m, and ρ is 0.5–0.8 within every stratum. Part of this is mechanical: a column whose
  canopy was shorter than the threshold cannot drop by it. The rise continues well above
  the threshold, though.
- **Rainfall:** gap fraction rises steeply from 5% to 24% (3 m) between 950 and 1,500 mm,
  which is the dry to moist transition. It is then about flat at 28–34%, with a peak of
  41% around 3,100 mm. In montane forest it falls with rainfall (ρ −0.47).
- **Elevation:** at 3 m, gap fraction peaks at 31% around 250–450 m and falls to 17% above
  900 m.
- **Slope:** nearly flat (25–30%).
- **Maria gust:** island-wide gap fraction is flat (22–28%) from 34 to 60 m/s and rises
  only in the windiest bins (31–34% above 60 m/s).
  - Within strata it rises in wet (28% → 50%) and moist (20% → 40%).
  - It falls in montane (ρ −0.42).
  - Unit ρ is 0.30 (3 m) and 0.35 (2 m).
- **Joint unit model:** R² 0.80 at 2 m and 0.73 at 3 m.
  - Canopy height is the largest drop-one loss (0.16 / 0.13), then gust (0.05 / 0.08),
    elevation (0.06) and temperature and rainfall (0.03–0.04).
  - Stratum adds almost nothing once these are in (≤ 0.004). The differences between forest
    types are carried by canopy height and climate.
- **Caveats:**
  - units are spatially autocorrelated, and the variables are correlated with each other;
  - C-CAP 2010 forest includes columns with almost no 2017 canopy (about 3% of forest is
    under 3 m CHM).

## Island scaling and the gap-area tail (user questions, 2026-12-01)

- **Scaling, following Espírito-Santo et al. 2014 (Nat. Commun. 5:3434):** a stratified ratio.
  Each stratum's sample gap fraction is multiplied by its island C-CAP 2010 forest area
  (30 m raster; dry 51,694, moist 293,455, wet 156,190, montane 11,505, total 512,844 ha).
  - Result: about 133,500 ha at 3 m (26.0%) and 220,500 ha at 2 m (43.0%).
  - Covered share of each stratum: dry 4.9%, moist 6.3%, wet 10.1%, montane 18.8%.
- **Split by gap size, 3 m, paper's classes (< 0.1, 0.1–5, ≥ 5 ha):** 51 / 36 / 13% of gap
  area (gaps ≥ 20 m² only: 47 / 39 / 14%). With classes < 1, 1–10, ≥ 10 ha: 75 / 17 / 8%.
  The paper's Amazon background split is 98.7 / 1.1 / 0.3%.
- **Does the model fit change this?** We used models fitted to all 3 m gaps to predict the
  area in gaps larger than the largest observed (194 ha), up to caps of 1,000 to 513,000 ha
  (`/workdir/cr657/m3/tail_area.R`, output `tail_area.csv`).
  - Fits at xmin 10 m² cannot be used for area: they are driven by the counts of small
    gaps. The power law predicts 3.4× the observed area within the observed range, and the
    lognormal predicts 0.86×.
  - Fits at the KS xmin of 311 m² reproduce the observed area within 3%. Share of all gap
    area predicted beyond 194 ha:
    - piecewise (best AIC) 0.9–1.3%;
    - exponential cutoff < 0.1%;
    - lognormal and Weibull 3–6%;
    - power law (α 2.10, worst supported) 7–20%, growing with the cap.
  - So the observed ≥ 5 ha share (13%) would be at most about 13–20%, and close to 13% under
    the better-supported models.
  - **Caveat:** the piecewise break (5.1 ha) is where gaps start hitting the coverage edge,
    so the steepening may partly be the flight-line width, not the forest.
