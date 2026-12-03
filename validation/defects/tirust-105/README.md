# huashengshao/TIRust#105: boxes next to oneloopmaster#32's collinear equal-mass class

`zz_issue_lanes.rs` part `olm32f1`: the box from real momenta with the third leg tilted by 2/k, k = 1, 2^10, 2^15, 2^20, 2^26, MadLoop-supplied and native conventions, ranks 0 to 3, every route against 1024 bits.

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `ZZ_PARTS=olm32f1 cargo test -p iregi-rust --test zz_issue_lanes -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
