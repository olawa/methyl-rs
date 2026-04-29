This fixture exercises the TSV-only `export-rsnap` command.

Reference commands:

```bash
methylartist-rs export-rsnap \
  --dmr expected.dmr.tsv \
  --merged-dmr expected.merged.dmr.tsv \
  --out-prefix sample

methylartist-rs export-rsnap \
  --dmr expected.dmr.tsv \
  --merged-dmr expected.merged.dmr.tsv \
  --out-prefix sample \
  --passing-only
```
