# Reproducing manuscript results

Run the commands below from the repository root after reading the main
README. The scripts start from existing VCFs or intermediate calculation
tables; read mixing and variant calling are outside this repository.
All input paths are illustrative. No study sample IDs or participant
data are distributed. Outputs use MCC/EC percentages (0–100), B fractions
(0–1), and percentage points for differences.

| Script | Analysis in the manuscript |
|---|---|
| model_performance.py | Four calibration conditions, LOPO and Bland–Altman (Figure 2) |
| mil_retention.py | Retained MIL counts and fractions (Supplemental Table 2) |
| external_contamination.py | B-value response to EC and optional MCC-like estimates (Figure 2, Supplemental Table 3) |
| extract_validation_inputs.py | Input preparation for legacy ECS/CPS analyses |
| cross_panel.py | Independent CPS calibration and fixed-MS transfer (Figure 3, Supplemental Table 4) |
| clinical_summary.py | Prenatal and postnatal cohort counts and comparison with supplied CC/STR results (Figure 4, Supplemental Tables 1 and 5) |
| regional_exclusion.py | Recalculation after excluding MILs in defined abnormal regions (Supplemental Table 6) |

## 1. Model development, LOPO and Bland–Altman (Figure 2)

Prepare the original 13 confirmed biological mother–offspring pairs,
with the independently prepared mixture VCFs. Use 56 levels per pair for
MIL retention: 0–50% in 1-point increments, then 60%, 70%, 80%, 90%, 100%.
Only 55 levels (0–90%) enter calibration and LOPO, totaling 715 points.

Use distinct compatible population AF exclusion lists for thresholds
0.05, 0.10, and 0.20. To calculate unfiltered B values, use an empty
headerless exclusion list. Do not try to reconstruct the AF > 0.05 list
using a source already restricted to AF > 0.10.

Example for AF010:

```bash
python3 scripts/extract_MILs.py \
  --manifest data/MS.tsv \
  --bed reference/xgen_probes_b50_hg19.bed \
  --blacklist reference/AF010.tsv --out results/MS_AF010_MILs

python3 scripts/calculate_B_value.py \
  --index results/MS_AF010_MILs/MIL_index.tsv \
  --out results/MS_AF010_B.tsv

python3 reproduce/model_performance.py \
  --input results/MS_AF010_B.tsv --out results/MS_AF010
```

Repeat for unfiltered, AF005 and AF020. The same code fits all conditions.
Alternatively provide the previously calculated B table with columns
`pair, MCC_pct, B_value`.

The calibration fits known MCC as the dependent variable and B as the
independent variable. LOPO omits one entire pair, fits the remaining
12 pairs and predicts the omitted pair. Negative predictions are set
to zero before calculating Pearson r, MAE, RMSE and Bland–Altman
statistics. The Bland–Altman difference is predicted minus simulated MCC,
with limits of agreement equal to mean difference ± 1.96 sample SD.

For the MCC-horizontal, B-vertical calibration plots, draw the line using
`plotting_B_slope` and `plotting_B_intercept` from the output model JSON
(the inverse equation of the MCC-on-B fit). Do not refit B on MCC.
Use `calibration_points.tsv` for the data and `LOPO_predictions.tsv`
for predicted-versus-known and Bland–Altman plots. The latter table
contains `BA_mean` and `BA_difference`.

## 2. MIL retention (Supplemental Table 2)

```bash
python3 reproduce/mil_retention.py \
  --af005 results/MS_AF005_MILs/MIL_index.tsv \
  --af010 results/MS_AF010_MILs/MIL_index.tsv \
  --af020 results/MS_AF020_MILs/MIL_index.tsv \
  --out results/MIL_retention
```

The inputs must refer to identical pair/gradient rows and consistent
unfiltered counts. The output has 728 rows (13 × 56), and reports the
unfiltered and retained counts plus retained fractions for all three AF
thresholds. Fractions are in units of 0–1; multiply by 100 for percentages.
The fraction is missing if no unfiltered MIL exists.

## 3. External contamination (ECS; Figure 2, Supplemental Table 3)

The genotype reference is the biological mother of the original
offspring, not the unrelated contaminating donor. EC is the fraction
of unrelated reads; it is not true MCC. The primary analysis calculates
and plots B values across EC levels for each of the four AF conditions.
There is **no regression fitted to EC dose**.

Supply five pairs, 56 gradient levels per pair, using columns
`pair, EC_pct, B_value` (and optionally `retained_MILs`).

```bash
python3 reproduce/external_contamination.py \
  --input data/ECS_AF010_B.tsv --mil-col retained_MILs \
  --out results/ECS_AF010
```

The command exports B values for the entire 0–100% EC gradient and
summary statistics. Repeat for each AF condition. For the reference
lines showing B at 0% MCC in Figure 2, use the corresponding MS
0% observations from `calibration_points.tsv`, not a regression on EC.

Separately, the manuscript reports mean nonnegative MCC-like estimates
under EC. To reproduce that additional numerical response statistic
and the derived estimates in Supplemental Table 3, use each AF
condition's own fitted MS model with `--model`. The historical AF010
mean of 1.596% is reproduced by summarizing the 0–50% EC observations
(N=255), rather than all 280 points:

```bash
python3 reproduce/external_contamination.py \
  --input data/ECS_AF010_B.tsv --mil-col retained_MILs \
  --model results/MS_AF010/model.json --summary-max 50 \
  --out results/ECS_AF010_with_MCC_like
```

The EC dose is never used as a target for MCC prediction errors. The
optional derived MCC-like value is not an estimate of true EC.

## 4. CPS cross-panel validation (Figure 3, Supplemental Table 4)

Four independent NanoWES 2.1–GRCh38 pairs are used. The independent
CPS calibration (Figure 3A) uses 220 points (0–90%, 55 per pair).
The transfer analysis (Figure 3B) applies the **unchanged xGen–GRCh37
model**, not the newly fitted CPS model.

```bash
python3 reproduce/cross_panel.py \
  --input data/CPS_AF010_B.tsv --mil-col retained_MILs \
  --model results/MS_AF010/model.json --out results/CPS_AF010
```

Omitting `--model` uses the stored final AF010 calibration. Outputs
include the independent calibration points and coefficients, fixed-MS
predictions and transfer performance. If the supplementary table
requires all 224 gradient rows, use `--include-100-transfer` and supply
the four 100% rows. The independent fit remains restricted to 0–90%.
Where no MIL or valid read depth exists, B and MCC are missing, not 0%.
Transfer metrics then include only observations with valid MCC estimates;
the output reports the input and missing counts.

### Obtaining ECS/CPS B values from existing data

The MS and clinical routes use the same core extractor in the main README.
This separate script retains the recovered ECS/CPS-specific historical
processing rules, including their record-handling differences. The recovered ECS and
CPS calculations used some different low/high-gradient parsing rules,
preserved in this separate input-preparation script. Full replay against
the original study VCFs remains to be completed.

For ECS, prepare a core-style manifest with `profile` set to
`external-low` for 0–50% rows and `external-high` for 60–100% rows.
Use the original child's biological mother VCF. The output B table has
a generic `MCC_pct` gradient column; use `--level-col MCC_pct` when
calling the ECS analysis.

```bash
python3 reproduce/extract_validation_inputs.py \
  --manifest data/ECS.tsv --profile external-low \
  --bed reference/xgen_probes_b50_hg19.bed \
  --blacklist reference/AF010.tsv --save-loci --out results/ECS_inputs
```

For CPS, prefer the original **pre-AF** Case2 locus tables used for the
historical recalculation, with manifest columns
`sample_id, pair, MCC_pct, case2_tsv` and optionally
`expected_case2_before`. The table is already probe-restricted and
quality-filtered; do not supply an AF005-retained table in its place.
The columns identify chromosome, position, REF, ALT, REF and ALT counts;
legacy capitalized names are accepted. The AF blacklist and the loci
must be on GRCh38. Match the original genome assembly conversion and
population resource preparation; this repository does not lift over
coordinates.

```bash
python3 reproduce/extract_validation_inputs.py \
  --manifest data/CPS.tsv --profile cps-preAF \
  --blacklist reference/AF010_hg38.tsv --expected-blacklist 6133007 \
  --save-loci --out results/CPS_inputs
```

Alternatively, the legacy CPS VCF route uses `cps-low` and `cps-high`
profiles at the two gradient ranges with the correct GRCh38 probe BED,
or explicit `--preoverlapped` for already intersected VCFs.
The low CPS parser historically permitted missing AD; the portable VCF
implementation rejects invalid AD at selected loci rather than silently
imputing reads. Prefer original pre-AF tables for closest reproducibility.
Use the emitted `B_values.tsv` with the response/transfer scripts.

### Display rounding

Core prediction uses the full-precision final MS equation. An older
supplemental workbook's ECS and CPS estimates were reproduced to three
decimal places using the manuscript-rounded AF010 equation
`MCC = 213.114 * B - 104.535`. That is a display/recalculation convention,
not a different regression. If reproducing those exact historical rounded
columns, explicitly pass a model JSON containing
`{"slope": 213.114, "intercept": -104.535}` for the supplemental output.
Keep full-precision coefficients for primary model application and
performance evaluation. Do not change the fitted model to match rounding.

## 5. Clinical application (Figure 4, Supplemental Tables 1 and 5)

Run the core clinical workflow for the approved eligible prenatal
(N=738) and postnatal (N=499) cohorts. Use their original QC decisions
and biological mother–offspring pairs. The pipeline does not infer
relatedness, triploidy, or the original independent comparator estimates.

For postnatal estimates:

```bash
python3 reproduce/clinical_summary.py \
  --input results/postnatal_MCC.tsv --expected-n 499 \
  --out results/postnatal_summary
```

For prenatal estimates, join the separately obtained Smeekens et al.
(CC) and STR results by unique sample ID; supply both comparator columns
as numeric percentages, leaving unavailable values blank or NA:

```bash
python3 reproduce/clinical_summary.py \
  --input data/prenatal_MCC_CC_STR.tsv --expected-n 738 \
  --cc-col CC_MCC_pct --str-col STR_MCC_pct \
  --out results/prenatal_summary
```

The five ranges are 0%, >0–<1%, 1–<5%, 5–<10%, ≥10%. Missing values
remain distinct. The script supplies per-method counts and joint
three-method group patterns, and tables of individual B-value and CC
comparisons for Figure 4C (both positive, log scale) and Figure 4D
(at least one estimate zero). No arbitrary positive replacement of zero
is applied. Actual approved eligibility decisions must be supplied.
Triploid samples may have MCC-like numerical outputs but cannot be
reliably quantified with the diploid calibration. They are not silently
removed from descriptive counts. This script uses supplied comparator
results; it does not replicate the separate CC or STR laboratory methods.

For historical summaries, specify column aliases as needed, e.g.
`--sample-col child --mcc-col strict_MCC_AF010_clamped_pct`.

## 6. Regional MIL exclusion (Supplemental Table 6)

Select the clinical samples with nonzero estimates and confirmed
abnormal genomic regions. Use a manifest `sample_id, loci_tsv` pointing
to the original AF010-retained MIL tables and a region TSV with
`sample_id, chrom, start, end`. Coordinates are 1-based inclusive, and
must use the same assembly as the loci. Leave both endpoints blank to
exclude an entire chromosome. Multiple affected regions use one row per
interval; each overlapping locus is removed at most once.

```bash
python3 reproduce/regional_exclusion.py \
  --manifest data/CNV_MILs.tsv --regions data/CNV_regions.tsv \
  --out results/regional_exclusion
```

The results contain MIL counts, REF/ALT sums, B values, differences and
MCC estimates before and after exclusion using the same fixed AF010
equation. If no locus overlaps, the result is unchanged; if no valid
depth remains, the recalculated B and MCC are missing. The calculations
assess robustness, not ground-truth correction. No CNV simulation
scripts are included.

## 7. Tests and verification

```bash
python3 -m unittest discover -s tests -v
```

The tests use fictional data and check software functionality; they do
not replace validation against study data. The code is a portable
reorganization of the calculation rules, not verbatim copies of every
internal script. Exact reproduction requires authorized original VCFs,
reference resources, cohort eligibility records, and comparison results.
Read mixing, variant calling and the independent comparator methods are
outside this repository. Full raw-data replay and exact equivalence of
the reconstructed GRCh37 AF exclusion list remain to be established.
