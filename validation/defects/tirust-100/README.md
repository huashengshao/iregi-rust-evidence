# huashengshao/TIRust#100: near-shell legs, binary64 pole vs higher precisions

`zz_c0double.rs`, test `zz_box_doubled`: the (m, H, m, 0) box with a doubled m line, `m` = 173, 4.7, 0.000511, on MadGraph's facade and the direct engine at 53, 106, 128, 256 and 1024 bits. Prints the exact inputs (`CDX` lines) and the analytic soft pole.

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `cargo test -p iregi-rust --test zz_c0double zz_box_doubled -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
