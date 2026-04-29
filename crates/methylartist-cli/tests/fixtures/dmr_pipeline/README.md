This fixture exercises the TSV-only DMR pipeline end to end.

Reference commands:

```bash
methylartist-rs dmr \
  --case case.native.segmeth.tsv \
  --control control.native.segmeth.tsv \
  --out actual.dmr.tsv \
  --min-abs-delta 0.25 \
  --min-informative-calls 2 \
  --min-informative-reads 1 \
  --require-density-pass \
  --max-q-value 0.05

methylartist-rs dmr-merge \
  --dmr actual.dmr.tsv \
  --out actual.merged.dmr.tsv \
  --max-gap 100 \
  --same-direction-only \
  --require-pass
```
