# TIRust evidence

This repository keeps public the validation evidence and the benchmark report data that [TIRust](https://github.com/huashengshao/TIRust) removed from its tree and its history on 7 November 2026 ([TIRust#15](https://github.com/huashengshao/TIRust/issues/15), [#16](https://github.com/huashengshao/TIRust/issues/16), [#20](https://github.com/huashengshao/TIRust/issues/20)).

## Source

- Copied from TIRust main at `01c9104b5e1b7897941024943826880d4b7eca38`, the last commit before the slimming. The history rewrite renamed it `42cc4415bc845e13004f267028ef0ffd71d0da5d`, which no longer has these files.
- `validation/`, `docs/data/` and the report sources are identical at `a0c4884cc5b4`, the commit cited by the benchmark summary and the release [`tirust-bench-20261106`](https://github.com/huashengshao/TIRust/releases/tag/tirust-bench-20261106). After the rewrite that commit is `0b1366a1723013929bf000f4921c8200fa8fe088`.
- Paths are unchanged. A `validation/<path>` or `docs/data/<file>` cited in TIRust's docs or source comments is at the same path here.

## Contents

- `validation/`: 8,262 files of test, benchmark and qualification evidence: inputs, results, logs, build records, and the drivers that ran COLLIER and IREGI.
- `docs/data/`: the report data (27 files), including `results.json` and the report seal `report-validation.json`.
- The full report that the slimming removed:
  - `docs/benchmark.typ` and the two files it includes (`docs/conventions.typ`, `docs/algebra-reuse.typ`);
  - `docs/benchmark.pdf`, the 90-page report sealed at `a0c4884` (timing capture 035, stability 039, amplitude 022);
  - `scripts/build-benchmark-report.sh`, `scripts/check-benchmark-report.py` and `scripts/build-reference.sh`.

## Left out

47 files (70.0 MiB) are not here. Most copy or patch Symbolica's source, which Symbolica's licence does not allow us to distribute. The rest are `sources.tar.gz` snapshots, which TIRust#15 excludes by name. [EXCLUDED.md](EXCLUDED.md) lists each file with its size and SHA-256. The maintainers keep them in their private backup of the old history.

Results of TIRust's Symbolica-based engine, such as directories named `symbolica/` with `result.json` and logs, and build records, are TIRust's own measurements and are kept.

## Rebuilding the report

From the root of this repository, with Typst 0.15.1:

```bash
typst compile docs/benchmark.typ docs/benchmark.pdf
```

`scripts/build-benchmark-report.sh` does the same with the report's fixed timestamp. It sources TIRust's `scripts/env.sh`, so run it in a TIRust checkout with this repository copied over it. Run that way, it rebuilds `docs/benchmark.pdf` byte for byte (SHA-256 `ddbc2ddcabffaeb5…`).

The 6 November report (timing 036, stability 040, amplitude 023) is the release asset `benchmark-full-20261106-a0c4884.pdf`. The release also has its text change, `benchmark-full-20261106-typ.patch`. The capture records are in `tirust-bench-20261106-evidence.tar.xz`.

The seal check `scripts/check-benchmark-report.py` passes on the old commit `a0c4884` with the 47 left-out files removed (629 sealed sources). It cannot pass on the rewritten history: the seal also covers `dependencies/symbolica-patches/provenance.json`, which the rewrite removed together with the Symbolica patches.

## Added later

Files that TIRust removed after the 7 November copy keep their TIRust path here.

- `docs/research/direct-engine/harness-scratch/prelim-cpu152.jsonl` (54 lines, SHA-256 `36246524240597846c6a1c28d8a7b8af32cb301b864f85c5d6c56fbdfad28b7e`): the preliminary same-CPU (CPU 152) IREGI and COLLIER timings of 30 October 2026 for the 18 opening inputs, cited by TIRust's `docs/research/direct-engine/benchmark-harness.md` (§0 and §7). Not an archival capture. Copied byte for byte on 3 December 2026 from TIRust main `a573685`, where commit `03ee6e5` had added it; TIRust then removed it from its tree.

## Licence

TIRust's own material is under the 0BSD licence in [LICENSE](LICENSE), as in TIRust. Outputs of other programs (MadGraph5_aMC@NLO/MadLoop, COLLIER, IREGI, NinjaRS, OneLOop) are kept as reference values under those programs' terms.
