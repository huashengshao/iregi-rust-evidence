# alphal00p/oneloopmaster#38: light lines after #35

`olm_zz_residuals.rs`: lines `tirust92-eHe0` (item 1), `olm35-r1`, `olm35-r3`, `olm35-m1` (items 3 to 5); item 1's lane 2656 and item 6 via `ZZ_POINTS`. `olm_zz_wm_etet.rs`: item 2 (two opposite light lines, all legs on the top shell).

## Run

Place `olm_zz_residuals.rs` as `tests/zz_residuals.rs` (and `olm_zz_wm_etet.rs` as `tests/zz_wm_etet.rs`) in alphal00p/oneloopmaster at cb60f3d. Run with `cargo test --release --features generated-evaluators --test zz_residuals -- --nocapture`. Item 2: `cargo test --release --features generated-evaluators --test zz_wm_etet -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
