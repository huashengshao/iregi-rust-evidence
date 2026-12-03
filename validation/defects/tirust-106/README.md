# huashengshao/TIRust#106: collinear raised massless lines after #71

`zz_issue_lanes.rs` part `f1hex`: the hexagon of #71's finding 1 with powers [1,1,3,1,1,1] and [1,1,2,1,1,1], ranks 0 to 3, every route against 1024 bits. Part `scan` (`ZZ_SCAN_N`, `ZZ_SCAN_POINTS`, `ZZ_SCAN_SEED`) draws random collinear points with a tripled massless line; it was not run for the issue.

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `ZZ_PARTS=f1hex cargo test -p iregi-rust --test zz_issue_lanes -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
