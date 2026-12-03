# huashengshao/TIRust#102: two-massless-line C0 inside binary64 boxes

`zz_issue_lanes.rs` part `lanes`, lane 18796, on every route at ranks 0 to 3. `zz_focus.rs` prints per-slot errors of selected lanes. The C0 itself, on every oneloop route: `olm_zz_residuals.rs` with `ZZ_POINTS` (see alphal00p/oneloopmaster#37).

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `ZZ_PARTS=lanes ZZ_LANE_IDS=18796 cargo test -p iregi-rust --test zz_issue_lanes -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
