# huashengshao/TIRust#104: light-line residuals after #92

`zz_issue_lanes.rs` part `lanes` (lanes 9938 and 2656 on every route), `zz_light_classify.rs` (the set, as in tirust-101), `zz_rand_light.rs` (the generator and the #92 route comparison), `zz_masters.rs` and `zz_focus.rs` (masters and per-slot errors of selected lanes). The oneloop side: `olm_zz_residuals.rs` and `olm_zz_wm_etet.rs` (alphal00p/oneloopmaster#38).

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `ZZ_PARTS=lanes ZZ_LANE_IDS=9938,2656 cargo test -p iregi-rust --test zz_issue_lanes -- --nocapture`. Place `olm_zz_residuals.rs` as `tests/zz_residuals.rs` (and `olm_zz_wm_etet.rs` as `tests/zz_wm_etet.rs`) in alphal00p/oneloopmaster at cb60f3d. Run with `cargo test --release --features generated-evaluators --test zz_residuals -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
