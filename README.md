# methylartist-rs

Rust compatibility engine for the methylation call extraction path in `methylartist`.

## `dump-calls`

`dump-calls` reproduces the semantics of Python `parse_methbam()` for a single indexed BAM/CRAM region:

- indexed region fetch
- `MM`/`Mm` and `ML`/`Ml` decoding
- CIGAR-based query to reference projection
- forward and reverse-strand handling
- exact-string motif filtering with reverse-strand motif offset behavior
- methylation thresholding with the same strict `>` boundary checks as Python
- optional HP tag capture
- optional read-name filtering

The command is intentionally limited to raw call extraction. It does not aggregate, smooth, plot, or write SQLite databases.

## `wgmeth`

`wgmeth` is a whole-genome aggregation layer built on top of `dump-calls` semantics:

- it reuses the same `MethCallReader`
- it bins by genomic interval and aggregates by `(chrom, pos0, mod_code)`
- it writes deterministic tabular outputs
- it does not re-implement MM/ML parsing or CIGAR projection

Current outputs:

- `<out-prefix>.dss.tsv`
- `<out-prefix>.bedmethyl.tsv`

Compatibility notes:

- `DSS` coverage is `methylated + canonical`
- ambiguous calls are tracked separately in the `bedmethyl`-style output
- `--motif` overrides `motifsize`
- `wgmeth` uses strict bin ownership so calls are not double-counted across bins
- `--threads` parallelizes indexed BAM window processing with one reader per worker; output remains deterministic
- `--summary` writes low-contention runtime counters to stderr after the run completes

## `segmeth`

`segmeth` is the first segment-level aggregator built on the same call stream:

- it reads BED intervals in file order
- it uses strict interval ownership for calls
- it groups calls by read name before segment summarization
- it supports optional phase filtering via `all`, `hp1`, `hp2`, or `unphased`
- it writes one deterministic TSV row per BED interval, including empty intervals
- it classifies reads as high-methylation, low-methylation, mixed, ambiguous-only, or weak-informative
- it uses exact-string motif matching only for now
- it reports a non-destructive density audit with motif counts, called-position counts, and a pass/fail reason
- it never drops BED rows based on density thresholds
- it can consume modkit-style bedMethyl input with `--bedmethyl`
- bedMethyl mode reconstructs call counts from coverage and percent methylation, so read-class columns are pseudo-read summaries rather than molecule-level BAM read classes
- unindexed gzipped bedMethyl genomic windows are processed in one sorted pass with per-bin counts
- `--threads` parallelizes BAM-backed interval processing only; bedMethyl streaming stays serial to preserve a single pass
- `--summary` writes runtime counters to stderr after the run completes
- it supports two output modes:
  - `--output-format native` keeps the Rust-native wide table with read classes and density columns
  - `--output-format methylartist` writes the Python-compatible segmeth TSV layout and column order
- a small compatibility harness lives in `scripts/compare_python_compat.sh` and compares a Python-generated TSV to Rust output with `diff`

The command currently focuses on methylated, canonical, and ambiguous read/call summaries plus density audit columns. It does not yet implement SQLite input, C/T conversion, DMR/GMM prediction, or plotting.

## `qc-plots`

`qc-plots` is a reporting layer over existing TSV output:

- it consumes native `segmeth` TSV files
- it does not read BAM/CRAM files or rerun methylation extraction
- it writes static SVG plots using Kuva
- it writes `summary.tsv` with aggregate QC counts
- `summary.tsv` includes mean, median, and weighted-global methylation fraction summaries for the native `segmeth` table

Current outputs:

- `methylation_fraction.svg`
- `informative_calls.svg`
- `called_motif_fraction.svg`
- `read_class_counts.svg`
- `density_filter_counts.svg`
- `summary.tsv`

Missing numeric values such as `NA` and `NaN` are skipped from numeric histograms.

## `dmr`

`dmr` is a first TSV-only candidate caller for comparing two native `segmeth` outputs:

- it consumes native `methylartist-rs segmeth` TSV files only
- it does not read BAM/CRAM, FASTA, bedMethyl, or MM/ML tags
- it matches case/control rows by `chrom`, `start`, `end`, and `mod_code`
- it emits all matched case rows with non-destructive `passes_filters` and `filter_reason` columns
- missing control rows are treated as hard errors in this first version
- it annotates each row with Fisher exact `p_value`, Benjamini-Hochberg `q_value`, and `odds_ratio`
- it does not compute smoothing, group-level statistics, or plots
- `--max-q-value` adds an optional `HIGH_Q_VALUE` filter after the existing deterministic thresholds

Example:

```bash
methylartist-rs dmr \
  --case case.segmeth.tsv \
  --control control.segmeth.tsv \
  --out case_vs_control.dmr.tsv \
  --min-abs-delta 0.25 \
  --min-informative-calls 10 \
  --min-informative-reads 2 \
  --max-q-value 0.05 \
  --require-density-pass
```

## `dmr-merge`

`dmr-merge` is a TSV-only region stitching step over `dmr` output:

- it consumes only `methylartist-rs dmr` TSV files
- it does not read BAM/CRAM, FASTA, bedMethyl, or MM/ML tags
- it sorts rows deterministically by genomic coordinates before merging
- it merges adjacent rows by `chrom`, `mod_code`, gap, and optional direction/pass constraints
- it does not perform any new statistical testing

Example:

```bash
methylartist-rs dmr-merge \
  --dmr case_vs_control.dmr.tsv \
  --out case_vs_control.merged.dmr.tsv \
  --max-gap 500 \
  --require-pass \
  --same-direction-only
```

## `dmr-plots`

`dmr-plots` is a TSV-only DMR reporting layer:

- it consumes `dmr` TSV output and optional merged DMR TSV output
- it does not read BAM/CRAM, FASTA, bedMethyl, or segmeth TSVs
- it writes static PNG plots plus summary/count TSVs
- it does not perform any new statistical testing

Current outputs:

- `delta_methfrac.hist.png`
- `abs_delta_methfrac.hist.png`
- `dmr_volcano.png`
- `dmr_summary.tsv`
- `direction_counts.tsv`
- `filter_reason_counts.tsv`
- `merged_dmr_length.hist.png` when `--merged-dmr` is supplied
- `merged_n_segments.hist.png` when `--merged-dmr` is supplied

Example:

```bash
methylartist-rs dmr-plots \
  --dmr case_vs_control.dmr.tsv \
  --merged-dmr case_vs_control.merged.dmr.tsv \
  --out-dir qc/
```

## `export-rsnap`

`export-rsnap` is a TSV-only export layer for rsnap-style track files:

- it consumes `dmr` TSV output and optional merged DMR TSV output
- it does not read BAM/CRAM, FASTA, bedMethyl, or segmeth TSVs
- it writes standard BED and bedGraph files that can be loaded by rsnap or inspected directly
- it does not perform any new statistical testing or visualization

Current outputs:

- `<out-prefix>.dmr.candidates.bed`
- `<out-prefix>.dmr.delta.bedgraph`
- `<out-prefix>.dmr.neglog10q.bedgraph`
- `<out-prefix>.dmr.merged.bed` when `--merged-dmr` is supplied
- `<out-prefix>.dmr.merged_delta.bedgraph` when `--merged-dmr` is supplied

Use `--passing-only` to skip rows where `passes_filters != true`.

Example:

```bash
methylartist-rs export-rsnap \
  --dmr case_vs_control.dmr.tsv \
  --merged-dmr case_vs_control.merged.dmr.tsv \
  --out-prefix sample \
  --passing-only
```
# methyl-rs
