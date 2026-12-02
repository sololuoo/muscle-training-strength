# Recalculate the skeletal-muscle study models

Run the analysis on Linux x86-64 with the versioned CPU environments described in [envs/README.md](envs/README.md). Use Python 3.10 or later for the command-line entry points. Each calculation writes to an analysis directory chosen by the user. The four RNA strength cohorts have distinct endpoints and sample keys. The three protein processing layers use the same study participants.

## Prepare study metadata and retrieve inputs

From the repository root, choose a working directory outside the repository. The following commands retrieve the original metadata of eight GEO series and the E-MTAB-15009 SDRF, rebuild the study design tables, and resolve the versioned manifest of 188 public research and resource files. For offline preparation, pass `--metadata-cache DIRECTORY` to select original GEO family SOFT files and the original SDRF. The helper accepts plain or compressed GEO records. It writes all derived clinical and sample metadata to the chosen working directory.

```bash
WORK="$PWD/../muscle-study-work"
python analysis_source/prepare.py --work-dir "$WORK"
cd "$WORK/analysis_source"
E="$PWD/.envs"
python run.py fetch --data-dir "$WORK/data" --jobs 4
```

The `fetch` command also accepts `--cache-dir DIRECTORY` for copies of already downloaded public files. For the RNA stage, request `--scope clinical --scope rna --scope resources`. For protein models, use `--scope clinical --scope protein`. For tissue training use `--scope training --scope resources`. Resource files are identified by version and content fingerprint and retain their providers' acquisition terms.

## Run the core tissue and strength analyses

```bash
python run.py analyse --stage rna --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
python run.py analyse --stage protein --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E" --protein-r-library "$E/proda-library"
python run.py analyse --stage training --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
```

For the endpoint joins alone, run `python workflow/analyse.py --scope clinical --data-dir "$WORK/data" --output-dir "$WORK/clinical-check"`. The regenerated records link 18 longitudinal leg-press measurements, 11 knee-torque pairs, eight composite 1RM responses, and two cross-sectional strength endpoints with 51 men each and 49 overlapping. The original GSE137832 participant table does not label the load unit. The fitted endpoint uses a within-source scale. QMT is excluded.

The clinical builder checks the registered source fingerprints before reading the original spreadsheets. In the verified GSE208639 workbook it omits worksheet row 5 in `Figure 3E`, the observation the source study excluded for pain at week 12. It takes the participant key directly from column A in that version.

The RNA stage writes complete primary and sensitivity tables for all five endpoints. Gene-level outputs are in `rna/results/rna/strength/` and unsigned target-expression outputs in `rna/results/rna/unsigned_regulon_supplement/`. The models retain their original filters, sample units, confidence intervals, bootstrap procedure and BH families. The protein stage fits the paired training models, fibre contrast, strength models and proDA missingness sensitivity. Its source random state for proDA was unavailable. A seeded replay retains its recorded seed and is compared with the original discovery identities. The `training` stage fits four paired contrasts across three studies and their pathway tests.

## Single-nucleus, regulatory and spatial analyses

The nuclear-model and regulatory stages regenerate their donor and library order from reviewed pseudobulk metadata and the specified paired exclusion. The original per-leg rules require at least 30 nuclei and 10,000 UMIs in each eligible aggregate and one measurement from each leg. The regulatory calculation preserves the stored trained-leg-first order within each donor and cell class.

The E-MTAB-15009 pipeline has two input layers. The 38 original H5 files and public sample key support per-library cell calling and quantitative marker evidence. The final pseudobulk counts and atlas also incorporate the study's 450 reviewed cluster decisions. If those review records are locally available, pass `--review-inputs DIRECTORY` during preparation with the original relative paths listed below.

| File inside the review input directory | Role |
|---|---|
| `nuclei/config/cluster_review.tsv` | Reviewed cluster labels, marker evidence and rule digests |
| `nuclei/config/review_rules.json` | Original version matching the rule digest in the decisions |
| `nuclei/config/review_export_format.tsv` | Reference checks for the 38 per-library barcode membership files |

The public repository includes the analysis code and redacted annotation rules. Exact reconstruction of this reviewed branch additionally requires those frozen input records. A reader with the public H5s can run the calling stage separately with `"$E/scrna/bin/python" nuclei/run.py --stage calling --data-dir "$WORK/data" --output-dir "$WORK/nuclear-calling" --rscript "$E/scrna/bin/Rscript"` and the nuclear R overlay in `R_LIBS_USER`.

For the exact nuclear, nuclear-model and regulatory stages, provide the study-specific paired exclusion as `ATLAS_EXCLUDED_DONOR` in the environment. The primary comparison includes 18 donors, after excluding one pair of legs from the deposited technical set of 19 donors. For the spatial branch, set `SPATIAL_OMITTED_DONOR` to the original donor key used for the leave-one-pair image sensitivity. The full-section and optical analyses use five pairs, and this sensitivity uses four. The key refers to the frozen sensitivity choice.

```bash
python run.py analyse --stage nuclei --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E" --nuclear-r-library "$E/nuclear-library" --workers 4
python run.py analyse --stage nuclear-models --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
python run.py analyse --stage regulatory --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
python run.py analyse --stage spatial --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
python run.py analyse --stage figure-sources --data-dir "$WORK/data" --output-dir "$WORK/models" --env-dir "$E"
```

The two regulatory filters each cover the full planned interaction family and can require hours. The `figure-sources` stage reads fitted models and atlas and spatial outputs. It builds the 16-block gene-member view and the 6,400 plotting rows used in Figure 3. The `Fig5_*` protein filenames map to final Figure 4, and `Fig4_*` RNA target files map to final Figure 5. Use the figure instructions in the top-level repository for the final journal layouts.

## Additional reproducibility checks

From the prepared working copy, check the three RNA feature-to-gene maps against the downloaded RefSeq reference, the original GSE184951 count file and org.Hs.eg.db 3.20.0. The command uses the RNA input scope and the scrna R installation.

```bash
python workflow/validate_annotations.py --data-dir "$WORK/data" --output-dir "$WORK/annotation-check" --rscript "$E/scrna/bin/Rscript"
```

After a reviewed nuclear run, verify the 38 source files, 450 cluster evidence files, 13 paired count-and-metadata checksums, and the atlas dimensions and hashes. The command writes a verification JSON into the nuclear results directory. Add `--pseudobulk-only` to check a run that has finished pseudobulk aggregation but has not yet produced the atlas. The full check reads the same `ATLAS_EXCLUDED_DONOR` value as the analysis.

```bash
python nuclei/verify_output.py "$WORK/models/nuclei"
```
