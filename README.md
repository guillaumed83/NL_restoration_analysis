# Restoration analysis core

This repository contains the lean analytical core for the Pamehac Brook (PB), Rose Blanche (RB), and Granite Canal (GC) restoration analyses. It preserves the accepted corrected inputs, 16 retained model routes, preparation/refitting interfaces, compact accepted summary CSVs, model-reporting contracts, and the code that produces the study summaries, manuscript CSV tables/figures, and 24 exploratory PNG/CSV pairs. It also includes a ready-to-view 20-file manuscript snapshot: Figures 2–9 as eight PNGs and 12 CSV tables.

Repository: <https://github.com/guillaumed83/NL_restoration_analysis>

## Reproducibility boundary

The included compact CSVs support model reporting and presentation generation without posterior fits. The 16 retained posterior `.rds` files are deliberately external to Git because they are large scientific assets. Their recorded decision distribution is 7 `ACCEPT`, 7 `ACCEPT_WITH_CAVEAT`, and 2 `FAIL`; the failed RB `m13c_psl` and GC `M13b` routes are retained as historical records but excluded from accepted summary generation. The exact files are published separately with the [v1.0 release](https://github.com/guillaumed83/NL_restoration_analysis/releases/tag/v1.0). `provenance/external_assets.csv` records their expected `fits/<study>/...` install paths, sizes, original timestamps, decisions, and accepted SHA-256 identities. `provenance/fit_manifest_v1.0.csv` maps each fit to its release bundle, while `provenance/release_assets.csv` freezes bundle sizes and hashes.

Mechanical compatibility means the retained code, inputs, contracts, model text, initializations, and output schemas execute as tested. Full posterior reproduction additionally requires the external fits; future refitting requires R, JAGS, and substantial computation. This repository does not claim a tested clean-machine recreation of the historical posterior fits.

## Requirements

The final acceptance used the R and package versions in `provenance/contracts/runtime_versions.csv`. Fit-free presentation needs base R plus the packages used by the relevant script (notably `ggplot2`, `ggrepel`, `cowplot`, `scales`, and `png`). Preparation uses `digest`. The verified fit downloader uses `digest` and `zip`. Retained-fit study-summary reproduction requires `coda`, the other installed summary dependencies, and the external fits; future fitting also requires `coda`. `rjags` and a system JAGS installation are needed only for explicit compilation or fitting. Ordinary preparation, model reporting, download, and presentation commands do not invoke JAGS.

## Downloading the retained fits

Run one of these commands from the repository root. Downloads are fixed to release `v1.0`; `latest` is never used.

```sh
Rscript --vanilla scripts/download_fits.R PB
Rscript --vanilla scripts/download_fits.R RB
Rscript --vanilla scripts/download_fits.R GC
Rscript --vanilla scripts/download_fits.R all
```

The public release is downloaded over HTTPS into ignored `work/release_cache/v1.0/` staging. Before installation, the script checks each bundle's exact byte count and SHA-256, rejects unsafe or unexpected ZIP members, and checks every extracted fit against its recorded size and SHA-256. Verified files are installed only at `fits/PB/`, `fits/RB/`, or `fits/GC/`. A matching existing fit is skipped without changing its bytes or timestamp; a conflicting file causes failure and is never overwritten. Set `RESTORATION_FIT_CACHE` to reuse another verified cache location.

The release also provides `fit_manifest_v1.0.csv` and `SHA256SUMS.txt` for independent verification. Source files and the 20-product manuscript snapshot are tracked in Git; fits remain release assets and are ignored by Git.

Run commands from the repository root in fresh sessions:

```sh
Rscript --vanilla scripts/summarise_models.R
Rscript --vanilla scripts/manuscript_models.R
Rscript --vanilla scripts/manuscript_PB.R
Rscript --vanilla scripts/manuscript_RB.R
Rscript --vanilla scripts/manuscript_GC.R
Rscript --vanilla scripts/manuscript_observed_RB.R
Rscript --vanilla scripts/explore_PB.R
Rscript --vanilla scripts/explore_RB.R
Rscript --vanilla scripts/explore_GC.R
```

The manuscript table writer creates CSV only; Word tables are intentionally out of scope. The exact 20-file manuscript snapshot below `outputs/manuscript/` is eligible for tracking, while other manuscript products and all products below `outputs/exploratory/` remain ignored. The seven presentation-refined PNGs are Figures 2, 3, 4, 6, 7, 8, and 9; their scientific values, keys, model decisions, probabilities, and conclusions are unchanged. Figure 2 uses horizontal probability text without leader segments and plotmath superscripts for biomass units. Figures 3, 4, 6, 7, 8, and 9 use the original manuscript-script structure: component axis titles are blank, one centered y-axis title occupies a dedicated left column for each two-row block, and `Year` occupies a dedicated row below each block. Figure 3 uses the same publication-scale tick, panel-title, axis-title, and legend typography as the other refined multi-panel figures. Figures 3, 6, and 8 use plotmath unit superscripts. Figure 9 uses the established restoration orange for its interval and point layers.

## Preparation, summaries, and fitting

The three preparation entrypoints are safe definition/preparation commands and do not fit models:

```sh
Rscript --vanilla scripts/refit_PB.R
Rscript --vanilla scripts/refit_RB.R
Rscript --vanilla scripts/refit_GC.R
Rscript --vanilla validation/validate_preparation.R
```

After accepted fits are installed, the accepted summary writers are:

```sh
Rscript --vanilla scripts/summarise_PB.R
Rscript --vanilla scripts/summarise_RB.R
Rscript --vanilla scripts/summarise_GC.R
```

Run summary regeneration in a disposable working copy if the checked-in accepted CSVs must remain untouched. Explicit future fitting is available only through `run_refit_PB()`, `run_refit_RB()`, or `run_refit_GC()` after sourcing the relevant script, and only to a fresh child of `fits/refit_candidates/`. The bounded compatibility driver in `scripts/test_refit_sampling.R` also requires an explicit run ID. Its new evidence and outputs default to ignored `validation/runs/refit_sampling/<run-id>/`; it does not overwrite historical checkpoint evidence.

`scripts/check_refit_compilation.R` is an explicit zero-iteration JAGS compile/initialization interface. It is not run by preparation or definition loading.

## Scientific status and limitations

RB `m13c_psl` and GC `M13b` remain historically failed/excluded exactly as recorded. ZIP routes retain their documented conditional-density caveats. Unsupported exploratory families were not invented. Other exploratory/runtime products, external fits and full posterior objects, static manuscript assets without editable source projects, and manuscript-managed documents are not part of this source core. Manual Word appearance review was not run because Word table generation was intentionally removed earlier.

`provenance/VERIFICATION.md` records the final acceptance boundary and results. `provenance/accepted_products.csv`, `provenance/manuscript_outputs.csv`, `provenance/source_inventory.csv`, and `provenance/external_assets.csv` define the compact accepted inputs, exact manuscript snapshot, source set, and external-fit requirements. Detailed historical evidence remains in the preserved local archive, not this repository.

No project license was present at curation time. Licensing remains a publication decision; this local source preparation does not publish or grant rights.
