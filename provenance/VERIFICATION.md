# Final verification and limitations

Final acceptance was completed on 2026-12-17 from a fresh relocated copy whose directory name contained a space. All code, corrected/model-ready data, compact contracts, and accepted CSV inputs came from the curated source. The only external runtime bindings were temporary local links to the 11 accepted fit files required by the three study-summary writers. Those links and all generated products were kept out of this delivered source.

## Acceptance results

- The PB, RB, and GC accepted summary writers read 4, 3, and 4 retained fits respectively and regenerated all 30 expected CSVs. PB 8/8, RB 13/13, and GC 9/9 were byte-identical and parsed-value-identical to the frozen accepted outputs.
- Model reporting regenerated both 16-row CSVs from compact authoritative diagnostic/WAIC records. Both were byte-identical and value-identical to the accepted outputs; no diagnostic or WAIC quantity was recomputed.
- Five active manuscript writers generated 20 owned files, including the four shared CSV tables and corrected observed-length figure. The three exploratory writers generated all 24 PNG/CSV pairs (48 files).
- Across the 68 manuscript/exploratory files, 66 were byte-identical. Two CSVs differed only in provenance source-path fields because runtime inputs moved from historical/deep or absolute locations to compact repository-relative contract paths: shared `Table_C2_effect_sensitivity.csv` (`effect_source`, `occupancy_source`) and PB exploratory `occupancy_contrasts.csv` (`source_file`). Column membership, row membership, scientific keys, numerical values, units, definitions, decisions, and conclusions were identical. Every PNG was byte-identical.
- All 16 retained preparation routes passed 176 fit-free checks covering corrected-to-model-ready frames, model-file and extracted-model-text identities, retained initialization fingerprints and repeatability, chain seeds/RNGs, monitor sets, and sampling settings. Preparation loaded no JAGS namespace and created no model object.
- Non-JAGS doubles confirmed the curated smoke interface still refuses public/protected summary destinations and retained-fit substitution before hashing or deserialization. Definition-only CLI loading returned zero; an invalid CLI request propagated a nonzero exit.
- Original accepted outputs and all 16 retained fit sizes/timestamps were rechecked against the one-time baseline after acceptance and packaging. Detailed receipts are external to this source tree.

The retained preparation contracts originated in the accepted Spec 11A evidence. Model-reporting and fit-record contracts are byte-preserved compact copies of the authoritative retained records. The accepted CSV product identities are recorded in `accepted_products.csv`; external fit requirements and previously accepted identities are recorded in `external_assets.csv`. `source_inventory.csv` inventories the final source and excludes its own digest to avoid self-reference.

## Spec 16A manuscript snapshot and presentation refinement

The curated source now includes the exact accepted 20-product manuscript set: Figures 2–9 as eight PNGs and 12 CSV tables. Figures 2, 4, 7, and 9 were regenerated once through their targeted writers with larger publication-scale text. Figure 2 additionally uses the specified colour-blind-accessible species fill mapping and omits its descriptive panel headings and embedded methodological footnote. The other 16 manuscript products are the accepted baseline bytes, including the relocated final Table C2 with repository-relative provenance paths. Scientific keys, model associations, numerical values, uncertainty intervals, probability strings and their group/facet associations, model decisions, and sensitivity conclusions are unchanged.

The removed Figure 2 explanation remains part of the documented interpretation: stacked segments are marginal posterior medians for individual species life-stages; total-biomass uncertainty is calculated from draw-wise sums; consequently, the stacked height need not equal the posterior median total.

## Targeted figure corrections

A subsequent targeted, fit-free correction regenerated only Figures 2, 6, 8, and 9. Figure 2 station probabilities are horizontal and collision-aware, and both biomass-density y axes render the `2` in `g/m^2` as a plotmath superscript. Figures 6 and 8 have no density/biomass section headings; those descriptors are y-axis labels with plotmath unit superscripts, and all component tick labels are 16 pt. Figure 9 uses the established restoration orange (`#D55E00`) rather than grey for interval and point layers. Figures 4 and 7 retain the earlier Spec 16A presentation refinements.

Independent non-writing checks confirmed exact identity of every accepted plotting input and retained model constant before and after these changes. Figure-component data were also identical for Figures 6, 8, and 9. The 16 unrelated manuscript products retained both hashes and timestamps. No fits were loaded, and no summaries, diagnostics, WAIC values, study-specific products, or manuscript text were regenerated.

## Shared y-axis-title follow-up

A final targeted presentation pass regenerated only Figures 2, 3, 4, 6, and 8. Figures 3, 4, 6, and 8 collect duplicate left-column labels into one vertically centered y-axis title for each two-row block and omit right-column y-axis titles. Figure 3 also omits its redundant density/biomass section headings and uses plotmath unit superscripts. Figure 2 retains horizontal collision-managed probability text but disables the small leader segments.

Independent non-writing validation returned 27/27 `PASS`: accepted plotting inputs, thresholds, colour mappings, model constants, and plotted component data were unchanged. The 15 unrelated manuscript products retained hashes and timestamps. No fits, summaries, diagnostics, WAIC values, tables, exploratory products, or manuscript text were loaded or regenerated.

## Original manuscript-layout restoration

A subsequent narrow correction replaced automatic patchwork axis-title collection and caption-based labels with the explicit structure retained in the original manuscript figure helper. RB Figures 3 and 4, GC Figures 6 and 7, and PB Figures 8 and 9 now place each shared y-axis title in its own left column and `Year` in its own bottom row. Component axis titles are blank. Figure 6 therefore has `Year` below both its density and biomass blocks, while Figure 7 again has its y-axis label and no lower-right caption. The same structure is used consistently for RB and PB.

The final targeted run regenerated those six PNGs only. All 14 unrelated manuscript products retained both hashes and timestamps. Independent non-writing validation returned 28/28 `PASS`: accepted plotting inputs, scientific constants, component data, model associations, numerical values, and probability values were unchanged; no fits or JAGS namespace were loaded. The presentation was visually inspected from rendered PNGs. Manual Word appearance remains `NOT_RUN/NOT_APPLICABLE` because tables are CSV only.

## Figure 3 typography follow-up

Figure 3 alone was regenerated with the established large-text option already used by the other refined multi-panel figures. Tick and panel-title text are 16 pt, shared axis titles are 18 pt, and legend text is 15 pt. The original manuscript shared-axis structure and plotmath unit superscripts are retained.

Independent non-writing validation returned 14/14 `PASS`: all accepted RB plotting inputs, scientific constants, and plotted component data were identical before/current. The other 19 manuscript products retained both hashes and timestamps. No fits, JAGS, summaries, diagnostics, WAIC values, tables, exploratory products, or manuscript text were loaded, regenerated, or edited.

The 16 retained fit records comprise 7 `ACCEPT`, 7 `ACCEPT_WITH_CAVEAT`, and 2 `FAIL`. RB `m13c_psl` and GC `M13b` are the two failed historical records and remain excluded from accepted summary generation. `coda` is required for retained-fit study-summary reproduction and for fitting; `rjags` and a system JAGS installation are required only for explicit compilation or fitting.

## Boundaries and not-run work

No JAGS compilation, adaptation, burn-in, sampling, posterior replacement, diagnostic/WAIC recomputation, unsupported exploratory family, or manuscript-text edit occurred. Full MCMC reproduction is **NOT_RUN** and is not required for this curation checkpoint. Manual Word appearance is **NOT_RUN/NOT_APPLICABLE** because Word table generation and redundant DOCX tables were intentionally removed earlier; manuscript tables are CSV only.

The 16 retained posterior files remain outside ordinary Git and are not in the source archive. A fresh clone can run fit-free presentation workflows from included compact CSVs. Posterior-derived study summaries additionally require the exact retained fits from the public `v1.0` GitHub release, installed at the paths in `external_assets.csv`; `scripts/download_fits.R` performs bundle and per-fit identity checks before installation. No DOI or Git LFS configuration is asserted.

RB `m13c_psl` and GC `M13b` remain historically failed/excluded. ZIP conditional-density caveats and all accepted model decisions remain unchanged. Other exploratory/runtime products, full posterior objects, static manuscript assets without editable source projects, and manuscript-managed documents are outside this analytical core. No license existed in the source archive; licensing remains a publication decision.

## Spec 17 publication boundary

Publication added only the verified fit-download interface, fixed release metadata, repository byte-preservation policy, and documentation needed for GitHub recovery. The three study bundles contain all 16 historical retained fits at their exact `fits/<study>/...` paths. The two historical failed/excluded routes, RB `m13c_psl` and GC `M13b`, are included for historical completeness and remain labelled `FAIL`; accepted summaries and model decisions are unchanged.

Before publication, all 16 originals were stream-hashed against their previously accepted identities, all three bundles were checked for exact membership and per-member hashes, and synthetic downloader validation passed selector, load-only, asset-hash, unsafe-member, wrong-membership, fresh-install, repeat-skip, and existing-conflict controls. GitHub clone/release recovery results and the exact publication commit are retained in the external Spec 17 receipt to avoid a commit/checksum circular dependency.
