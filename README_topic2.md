# Topic 2 (Chapter 5): How robust are the district hotspots?

Code for Objective 4: testing whether the overweight/obesity hotspots and coldspots from Topic 1 stay the same when the analysis choices change. The choices tested are:

- **A** the spatial weights / neighbourhood graph
- **B** the hotspot decision rule and multiple testing
- **C** DHS GPS displacement of cluster coordinates
- **D** the areal unit (cluster, district, 16 regions, 10 regions)

Topic 2 reuses Topic 1's data and results. **Run Topic 1 first** (`source("run_all.R")`). After that:

```r
source("run_topic2.R")      # runs scripts 10-16 in order
```

Every output goes to `output/topic2/` (`tables/`, `figures/`, `models/`, `displacement/`). No Topic 1 file is overwritten.

---

## 1. What the analysis does (a paragraph for your Methods)

We tested how robust the Topic 1 hotspot classification was along four axes.

**(A) Spatial weights.**
- Getis–Ord Gi* was recomputed under seven weight schemes: queen and rook contiguity, symmetric k-nearest neighbours (k = 4, 6, 8), a fixed distance band, and inverse-distance weights. It was run on both the model-based district medians and the direct weighted proportions.
- The Bayesian model selected in Topic 1 was refitted with two other neighbourhood graphs (rook and 6-nearest-neighbour).
- Agreement with the main classification was measured with Cohen's kappa.

**(B) Decision rules.**
- Gi* p-values were taken both from the normal approximation and from 19,999 conditional permutations. They were adjusted by Benjamini–Hochberg, Benjamini–Yekutieli, Holm and Bonferroni.
- The Bayesian exceedance cut-off was varied (0.70/0.30 to 0.95/0.05).
- We also used a Bayesian false-discovery-rule. It lists the largest set of districts whose average posterior probability of *not* exceeding the national prevalence stays below 5% or 10%.

**(C) GPS displacement.**
- The DHS displacement was repeated in Monte Carlo replicates (20 by default). Urban clusters moved up to 2 km; rural clusters up to 5 km, or 10 km for a random 1%. Each cluster stayed within the region used by the survey: the 10 old regions for 2003–2014 and the 16 regions for 2022.
- Clusters were reassigned to districts. The direct estimates, Gi* and (optionally) the Bayesian model were then recomputed.
- We recorded the share of replicates in which each district stayed a hotspot.

**(D) Areal unit.**
- Gi* was run at cluster level (8 nearest neighbours).
- Regional prevalence was estimated two ways: design-based, and from the same model refitted with regions as the areas.
- District hotspots that a region-level analysis would hide were counted, along with the population living in them.

**Synthesis.** A district-year is called a **robust hotspot** when it is a hotspot in the main model and stays one under:
- both alternative graphs;
- the 0.90 cut-off;
- the 10% Bayesian FDR list;
- at least 80% of displacement replicates.

Otherwise it is **fragile**. Coldspots are classified the same way.

## 2. Before running

- Topic 1 must be complete. `10_t2_prepare.R` checks for every file it needs and writes `T2_00_inputs_check.csv`; it stops if any are missing.
- The WorldPop rasters from `02b_urban_shares.R` must be in place. They are used for district populations and population-weighted regional urban shares.
- No new packages are needed beyond `00_setup.R` and R-INLA.

## 3. Scripts and run time

| Script | Part | What it does | Approx. time* |
|---|---|---|---|
| `R/config_topic2.R` | – | All Topic 2 settings (sourced by every script) | – |
| `R/topic2_functions.R` | – | Weights, Gi*, refits, displacement, reassignment, kappa | – |
| `10_t2_prepare.R` | – | Checks inputs; district population; region polygons | < 1 min |
| `11_t2_weights_gistar.R` | A1 | Gi* under 7 weight schemes × 2 inputs × 4 surveys | 1–2 min |
| `12_t2_weights_bayes.R` | A2 | Refits the best model with rook and kNN-6 graphs | 2 model fits |
| `13_t2_multiplicity.R` | B | Permutation p-values, corrections, cut-offs, Bayesian FDR | 2–5 min |
| `14_t2_displacement.R` | C | Monte Carlo GPS re-displacement | N_DISPLACE model fits |
| `15_t2_areal_unit.R` | D | Cluster Gi*, regional direct and model estimates | 2 model fits |
| `16_t2_synthesis_figures.R` | S | Robustness verdicts, tables S1–S3, figures F20–F26 | < 1 min |

\*Each model fit takes about as long as one Topic 1 fit of the selected model on your machine. Script 14 is the slow one: with `DISPLACE_REFIT = TRUE` and `N_DISPLACE = 20` it takes about 20 fits. It saves each replicate to `output/topic2/displacement/rep_XXX.rds`, so if it is stopped, re-running it resumes where it left off. For a quick first pass, set `N_DISPLACE <- 5`, or `DISPLACE_REFIT <- FALSE` (Gi* on direct estimates only, which takes seconds per replicate). Refitted models are also saved in `output/topic2/models/` and reloaded on re-runs. Delete a saved model to force a refit.

## 4. Outputs → Chapter 5

All tables are in `output/topic2/tables/`.

**A. Spatial weights**

| File | Shows |
|---|---|
| `T2_A1_weights_summary.csv` | Neighbours per district (mean, min, max) for each scheme |
| `T2_A1_gistar_weights_long.csv` | Gi* z, p and class for every district × year × scheme × input |
| `T2_A1_gistar_weights_agreement.csv` | Hot/cold counts per scheme and kappa versus queen (Topic 1) and versus the Bayesian classes |
| `T2_A2_bayes_graph_estimates.csv` | District estimates and exceedance probabilities under each alternative graph |
| `T2_A2_bayes_graph_agreement.csv` | Hot/cold counts, kappa versus the main model, correlation and maximum difference of medians, WAIC/DIC, φ |
| `T2_A2_bayes_graph_persistence.csv` | Persistent hotspots under each graph versus the main model |

**B. Decision rules**

| File | Shows |
|---|---|
| `T2_B1_gistar_corrections_long.csv` | Gi* analytic and permutation p-values with every correction |
| `T2_B1_gistar_corrections_summary.csv` | Hotspot counts per correction; kappa versus the Bayesian classes |
| `T2_B2_bayes_cutoffs.csv` | Hot/cold counts at each exceedance cut-off; kappa versus 0.80/0.20 |
| `T2_B2_bayes_cutoffs_persistence.csv` | Persistent hotspots at each cut-off |
| `T2_B3_bayes_fdr_districts.csv` | Which districts enter the 5% and 10% Bayesian FDR lists |
| `T2_B3_bayes_fdr.csv` | Expected false-hotspot rate of the main rule, and the FDR list sizes |

**C. GPS displacement**

| File | Shows |
|---|---|
| `T2_C1_reassignment.csv` | % of clusters (and women) moved to another district per year, urban/rural |
| `T2_C1_reassignment_by_rep.csv` | The same per replicate |
| `T2_C1_cluster_reassignment.csv` | For each cluster: share of replicates it changed district; number of destinations |
| `T2_C2_displacement_agreement.csv` | Mean, min and max over replicates of hot counts and kappa (Gi* and Bayesian) |
| `T2_C3_district_stability.csv` | For each district-year: share of replicates hot or cold; whether the main class is stable |
| `T2_C4_persistence_stability.csv` | How often each persistent hotspot stays persistent |

**D. Areal unit**

| File | Shows |
|---|---|
| `T2_D1_cluster_gistar.csv` | Cluster-level Gi* (kNN-8, BH) |
| `T2_D1_cluster_vs_district.csv` | Share of hot clusters inside district hotspots and outside them |
| `T2_D2_region_direct.csv` | Design-based regional prevalence (16 and 10 regions) |
| `T2_D2_region_model.csv` | Model-based regional prevalence and exceedance classes |
| `T2_D3_unit_agreement.csv` | Kappa (district vs region); hotspots masked at region level |
| `T2_D3_masked_hotspots.csv` | The masked hotspots, with population |

**Synthesis**

| File | Shows |
|---|---|
| `T2_S1_robustness_districts.csv` | Every district-year: each check (TRUE/FALSE), number passed, verdict |
| `T2_S2_robustness_summary.csv` | Robust vs fragile hotspots and coldspots per year (the headline Chapter 5 table) |
| `T2_S3_robust_persistent_hotspots.csv` | Persistent hotspots and whether each is robust |

**Figures** (`output/topic2/figures/`)

| Figure | Shows |
|---|---|
| F20 | Gi* hotspot maps under each weight scheme (latest survey) |
| F21 | Kappa heatmap: each scheme versus Topic 1 |
| F22 | Bayesian hotspot maps under the main, rook and kNN-6 graphs |
| F23 | Hotspot counts by Gi* correction and Bayesian cut-off |
| F24 | Cluster reassignment under displacement; map of the share of replicates each district is hot |
| F25 | Cluster-level Gi* versus district and region classes |
| F26 | Robustness verdict map (latest survey) and robust persistent hotspots |

## 5. Analysis decisions (adopted; check with supervisors)

1. **Main comparator.** Topic 1's selected model and its 0.80/0.20 exceedance rule. Every variant is compared against this.
2. **Gi\* weights.** Binary, self-inclusive weights (Gi\*). kNN graphs are made symmetric. Islands are joined to their nearest district, as in Topic 1. The distance band is the smallest that gives every district at least one neighbour. Inverse-distance weights (1/km) apply within twice that band.
3. **Multiplicity.** Benjamini–Hochberg is the main correction. Bonferroni and Holm are shown as conservative bounds and BY as the dependence-robust FDR. Permutation p-values are rank-based, computed by our own conditional permutation (19,999 draws per district), so the smallest attainable p is 0.0001, below the Bonferroni threshold 0.05/260 = 0.00019.
4. **Bayesian FDR.** Districts are ranked by exceedance probability. The longest list whose mean (1 − P) is ≤ α is kept. This follows Newton et al. (2004).
5. **Displacement.** Settings follow the DHS rule (Burgert et al. 2013): 2 km urban, 5 km rural, 10 km for 1% of rural clusters, and the point stays inside the DHS survey region (some surveys since 2008 were further restricted to the admin level below it). Constraining to the 10 old regions for 2003–2014 and the 16 for 2022 may therefore allow more movement than DHS did, so the reassignment is best read as an upper bound. Re-displacing already-displaced points adds noise to noise. It measures how sensitive the results are to positional error of the size DHS introduces, not where the true locations are.
6. **Robust share.** A hotspot counts as stable under displacement when it is hot in ≥ 80% of replicates (`ROBUST_SHARE`).
7. **Regions as areas.** The same model and priors are used, with regions as the spatial units. Regional urban shares are the WorldPop population-weighted means of the district shares.

Every setting is in `R/config_topic2.R`. Change it there, not in the scripts.

## 6. Key references for the Methods

- Getis A, Ord JK (1992). *Geographical Analysis* 24:189–206; Ord JK, Getis A (1995). *Geographical Analysis* 27:286–306.
- Benjamini Y, Hochberg Y (1995). *JRSS-B* 57:289–300; Benjamini Y, Yekutieli D (2001). *Annals of Statistics* 29:1165–1188.
- Newton MA et al. (2004). *Biostatistics* 5:155–176.
- Burgert CR et al. (2013). *Geographic displacement procedure and georeferenced data release policy for the DHS*. DHS Spatial Analysis Reports 7.
- Perez-Heydrich C et al. (2013). *Guidelines on the use of DHS GPS data*. DHS Spatial Analysis Reports 8.
- Openshaw S (1984). *The Modifiable Areal Unit Problem*. CATMOG 38.

Verify these against the papers before citing them, as was done for Chapters 1–4.

## 7. Troubleshooting

- **"Missing Topic 1 inputs"**: run `run_all.R` first; the inputs check lists what is missing.
- **Script 14 stopped part-way**: just run it again; finished replicates are reloaded.
- **"WorldPop raster missing"**: run `R/02b_urban_shares.R`.
- **A replicate prints "N points kept at original location"**: no valid new location was found inside the region after 100 tries (usually clusters on the coast or a border). A handful is normal; many suggests the region polygons don't match the clusters' years.
- **Kappa is 0 with high % agreement**: one of the two classifications has only one class (e.g. no hotspots and no coldspots), so chance agreement equals observed agreement. The hot/cold counts in the same row still apply. Kappa is NA only if both maps have the same single class.
