# segmeth compatibility fixture

This directory contains the checked-in Python golden used by the Rust compat test.

## Python command used to generate the golden

```bash
env -u PYENV_VERSION python3 /Users/olwal516/dev/methylartist/methylartist segmeth \
  -b /private/tmp/methylartist-compat-3MeoKC/sample.bam \
  -i /private/tmp/methylartist-compat-3MeoKC/segments.bed \
  -o /private/tmp/methylartist-compat-3MeoKC/python.tsv \
  --ref /private/tmp/methylartist-compat-3MeoKC/tiny.fa \
  --motif CG \
  --mods m
```

The tiny BAM/FASTA/BED fixture is synthesized in the Rust test before comparison.

## Rust command used in the test

```bash
cargo test -q -p methylartist-cli --test segmeth segmeth_cli_matches_python_compat_fixture
```

The test compares Rust output against `expected_python_segmeth.tsv` only; it does not depend on Python at test time.
