# zeasel — Zig reimplementation of the Easel sequence-analysis library (follows C Easel)

Status: paused. May be resumed as a sequence tool and as the base of zhmmer.

## Checks

```bash
zig build test     # all tests; pass = exit 0
zig build tools    # CLI tools (zeasel-seqstat, zeasel-reformat, zeasel-seqfetch)
```

## Reference & data

- Reference implementation: C Easel (Eddy/Rivas lab), source at https://github.com/EddyRivasLab/easel. Behaviour and numeric conventions follow it unless listed below.
- zhmmer depends on this repo by path (`../zeasel` in its `build.zig.zon`). Any public API change here ripples into zhmmer; check it still builds.

## Invariants

- Sequences are digital-only (`[]u8` codes); text via `alphabet.textize()`. No sentinel bytes at either end, unlike Easel's `ESL_DSQ`.
- Easel compatibility: Jenkins checksums, PAML alphabet permutation, percent identity divides by MIN(len1, len2), normal CDF is erfc-based.
- Binary formats: zeasel writes its own formats (dsqdata `ZSQD`, SSI `ZSSI`). Readers also accept Easel's formats (dsqdata v1 `.dsqi/.dsqm/.dsqs`, SSI v3.0), auto-detected by magic bytes.
- MSA, `Matrix` and similar operations return new objects (`sequenceSubset`, `selectColumns`, `minimGaps`, `noGaps`, `reverseComplement`, `Matrix.scale()`); no in-place mutation.

## Gotchas

- Tests are inline `test` blocks in each module, not separate files. A new module must be added to `src/root.zig` (both the re-export and its `test` block) or its tests never run.
