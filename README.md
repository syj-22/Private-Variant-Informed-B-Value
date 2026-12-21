# Private-Variant-Informed B-Value Model

A research implementation for maternal cell contamination (MCC) estimation
using paired maternal–offspring exome sequencing (ES) variant calls.

The workflow starts with single-sample VCFs, identifies maternal-informative
loci (MILs), excludes common population variants, calculates the B value,
and estimates MCC using a fixed linear calibration. It also supports
rebuilding the calibration from independently prepared samples with known
MCC levels. No read-mixing or variant-calling code is required to use the
workflow on existing VCFs.

## Requirements

- Python 3.10 or later (standard library only).
- BEDTools, for intersecting VCFs with the capture-probe BED.
- POSIX `sort`, for the population AF exclusion list.
- A capture-probe BED (0-based, half-open) and population AF VCFs on the same
  reference assembly as the maternal and offspring VCFs.

The original xGen analysis used GRCh37 (hg19) and the
`xgen-exome-research-panel-probes_b50_hg19.bed` probe file (50-bp padding).
For other capture panels or genome assemblies, provide corresponding
reference files. In particular, do not use GRCh37 population variant
coordinates for GRCh38 VCFs. BED and VCF chromosome naming must agree
before BEDTools intersection. Genome assembly conversion is not performed
by this workflow.

The population resource used gnomAD v2.1 exomes and genomes. For exact
reproduction of the study, the original database preprocessing, reference
assembly, probe file, and input VCFs must be matched. The original GRCh37
AF > 0.10 union contained 7,848,016 unique variant keys.

## Input VCFs and eligibility

Use one sample per VCF, with `FORMAT/GT`, `FORMAT/AD`, and the original
pipeline's INFO annotations `DP` and `set=snv`. Plain VCF and gzip-compressed
VCF inputs are supported. Use the same variant representation in the two
VCFs and in the population AF resource. The study used the original
pipeline's SNV representation; this implementation does not decompose,
normalize, or reinterpret multiallelic genotype/AD fields. Generic VCFs
without the required annotations are not direct substitutes for these
inputs.

Only biologically related mother–offspring pairs that have passed identity
and relationship QC should be supplied. The workflow does not perform
relationship QC or detect triploidy. The diploid-calibrated estimate is not
reliably interpretable in triploid samples. Copy-number abnormalities
overlapping MILs may influence estimates. This implementation is for
research, not an automated clinical diagnosis.

## Calculation

1. Restrict both VCFs to the specified probe regions using
   `bedtools intersect -header -a input.vcf -b probes.bed`.
2. Retain records with FILTER=PASS, QUAL ≥ 500, INFO/DP ≥ 50,
   INFO/set=snv, valid REF/ALT allele counts with positive total depth,
   and exclude mitochondrial records.
3. Match records by chromosome, 1-based position, REF and ALT. Select
   maternal GT=1/1 and offspring GT=0/1 (strict genotype coding).
4. Exclude variant keys with AF > 0.10 in either gnomAD exomes or genomes.
   The cutoff is strict: variants with AF equal to 0.10 are not removed
   solely on that basis. A missing key is retained, not assigned an AF of
   zero.
5. Calculate B from the offspring allele counts at retained MILs:

   B = ΣALT / (ΣREF + ΣALT)

6. Apply the fixed AF010 calibration:

   MCC (%) = max(0, 213.1139036283 × B − 104.5345164420)

The calibration is ordinary least squares with known MCC percentage as the
dependent variable and B as the independent variable. It is not obtained
by fitting B on MCC and algebraically inverting the regression.

If no valid retained read depth remains, the estimate is missing (not zero).
Negative predictions are set to zero. The model was fitted over 0–90% MCC;
predictions outside the calibration range are not capped and should be
interpreted with caution.

## Workflow

Run the following commands from the repository root.

### 1. Build the population AF exclusion list

```bash
python3 scripts/build_gnomad_blacklist.py \
  --vcf reference/exomes.vcf.gz reference/genomes.vcf.gz \
  --af 0.10 --out reference/AF010.tsv
```

Use assembly-matched gnomAD exome and genome site VCFs containing
allele-specific INFO/AF. The program builds the union of distinct SNV
allele keys with AF > 0.10. It accepts multiple input files, including
per-chromosome VCFs. It splits AF values by ALT allele. The resulting
headerless TSV has four columns: chromosome, position, REF, ALT.

An existing compatible AF010 exclusion list can be used instead. The
builder implements the AF-union rule based on the recovered resource
preparation code; the exact original GRCh37 database preprocessing was
not fully archived. For reproducibility, use the original list when
available. The number of unique keys can be checked with
`--expected-blacklist 7848016` in step 2 for the study's GRCh37 list.

### 2. Extract MILs

Prepare a tab-separated sample manifest with the columns below. Each
`sample_id` must be unique. VCF paths are absolute or relative to the
manifest directory.

| sample_id | pair | child_vcf | mother_vcf |
| --- | --- | --- | --- |
| sample01 | pair01 | data/offspring.vcf.gz | data/mother.vcf.gz |

```bash
python3 scripts/extract_MILs.py \
  --manifest samples.tsv \
  --bed reference/probes.bed \
  --blacklist reference/AF010.tsv \
  --out results/MILs
```

If the VCFs have already undergone the same probe intersection, replace
`--bed reference/probes.bed` with `--preoverlapped`.

Model development and clinical application use the same extraction
procedure, retaining all quality-passing maternal–offspring matches.
Repeated variant records are not automatically removed. The output
reports repeated keys in each input, and the program warns when they
occur. Review repeated records before interpretation because they can
increase a locus's contribution to the pooled B value. In the historical
clinical result tables, all 1,237 samples had zero repeated keys after
quality filtering. The separate legacy ECS/CPS replay procedures are
described in the manuscript reproduction README.

Outputs:

- `MIL_index.tsv`: sample ID, pair, optional known MCC level, retained
  MIL count, repeated-key counts and filtering information.
- `retained_MILs/<sample_id>.tsv`: retained locus keys and offspring
  REF/ALT read counts.

The output directory must not already exist.

### 3. Calculate B values

```bash
python3 scripts/calculate_B_value.py \
  --index results/MILs/MIL_index.tsv \
  --out results/B_values.tsv
```

Output columns include the retained MIL count, summed REF and ALT reads,
B value, and a status field.

### 4. Estimate MCC using the fixed model

```bash
python3 scripts/estimate_MCC.py \
  --input results/B_values.tsv \
  --out results/MCC_estimates.tsv
```

The final output includes the estimated MCC percentage
(`MCC_estimate_pct`). No recalibration is performed in this step.

### 5. Rebuild the calibration (optional)

To reconstruct a model, provide independently generated VCFs at known
MCC levels. Add an `MCC_pct` column to the sample manifest, using
percentage units (0–100 rather than 0–1). Assign a consistent `pair`
identifier to all observations from the same maternal–offspring pair.

The study's modeling range consisted of 0–50% in 1% increments and
60%, 70%, 80%, and 90%: 55 observations per pair, 13 pairs, 715
observations in total. Any 100% observations are excluded from this
default calibration.

```bash
python3 scripts/extract_MILs.py \
  --manifest calibration_samples.tsv \
  --bed reference/probes.bed \
  --blacklist reference/AF010.tsv \
  --out results/calibration_MILs

python3 scripts/calculate_B_value.py \
  --index results/calibration_MILs/MIL_index.tsv \
  --out results/calibration_B.tsv

python3 scripts/fit_calibration_model.py \
  --input results/calibration_B.tsv \
  --families 13 --out results/calibration
```

The fitting script checks the specified family count, gradient
completeness, and duplicated family/gradient records. It writes
`model.json` (slope, intercept, R² and N) and
`calibration_points.tsv`. Precomputed B values may also be supplied
using a TSV with `pair`, `MCC_pct`, and `B_value` columns.

For a different set of calibration levels, use
`--allow-custom-gradients` and specify the appropriate family count.
To use a newly fitted model instead of the fixed AF010 model:

```bash
python3 scripts/estimate_MCC.py \
  --input results/B_values.tsv \
  --model results/calibration/model.json \
  --out results/MCC_custom.tsv
```

## Example

All files in `examples/` contain fictional records and are provided
solely to illustrate the input and output formats. No participant data
are included.

```bash
python3 scripts/build_gnomad_blacklist.py \
  --vcf examples/gnomad_example.vcf \
  --out demo_AF010.tsv

python3 scripts/extract_MILs.py \
  --manifest examples/application.tsv \
  --preoverlapped --blacklist demo_AF010.tsv \
  --out demo_MILs

python3 scripts/calculate_B_value.py \
  --index demo_MILs/MIL_index.tsv \
  --out demo_B.tsv

python3 scripts/estimate_MCC.py \
  --input demo_B.tsv --out demo_MCC.tsv
```

The example uses VCFs with all records within the illustrative probe
region. To include the actual BEDTools step, replace `--preoverlapped`
with `--bed examples/probes.bed`.

Expected final values are in `examples/expected_output.tsv`.
The fictional calibration input demonstrates fitting on a smaller
gradient:

```bash
python3 scripts/fit_calibration_model.py \
  --input examples/calibration.tsv \
  --allow-custom-gradients --out demo_calibration
```

These examples demonstrate usage, not clinical performance.

## Scope and reproducibility

This is a portable implementation of the core study workflow, reorganized
from the original R and Python calculation rules. It is not an unchanged
copy of the internal scripts. It excludes read mixing, original figure-layout files, internal computing paths,
patient identifiers and individual-level study data. Additional manuscript
analysis scripts are provided separately in [reproduce/](reproduce/README.md).

The exact study VCFs, reference resources and probe files must be obtained
through appropriate authorization; they are not distributed here.

For manuscript figure analyses, statistical summaries and regional exclusion,
see [Manuscript reproduction](reproduce/README.md). Automated synthetic tests
are provided in `tests/`. The code has also been checked against selected
study inputs and previously exported study results. Full raw-data replay
and exact equivalence of the rebuilt GRCh37 AF exclusion list have not
yet been established.
