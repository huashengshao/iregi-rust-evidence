# alphal00p/oneloopmaster#39: Float C0 just above the Coulomb threshold

`olm_zz_residuals.rs`: lines `olm34-r4` (ten masses, four epsilons, all routes against 2048 bits). Lines `olm34-r3` are the boxes at the exact threshold, which were not filed (2048-bit value non-finite).

## Run

Place `olm_zz_residuals.rs` as `tests/zz_residuals.rs` (and `olm_zz_wm_etet.rs` as `tests/zz_wm_etet.rs`) in alphal00p/oneloopmaster at cb60f3d. Run with `cargo test --release --features generated-evaluators --test zz_residuals -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
