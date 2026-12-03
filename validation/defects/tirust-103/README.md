# huashengshao/TIRust#103: electron line on the same shift as a massless line

`zz_degen_s.rs`, family `co`: rank-0 (e, H, e, 0) boxes with two coincident shifts in four labellings on MadGraph's facade, against 1024-bit partial fractions of two triangles (`[C0(drop j) - C0(drop i)] / (m_i^2 - m_j^2)`) and against the 1024-bit engine on the box. `ZZ_EXACT_ABOVE=1e-4` prints exact inputs (`DGX` lines); `ZZ_LIGHT` sets the light mass (b quark check: 4.7).

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Command: `ZZ_EXACT_ABOVE=1e-4 cargo test -p iregi-rust --test zz_degen_s -- --nocapture`.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
