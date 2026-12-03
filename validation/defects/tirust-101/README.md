# huashengshao/TIRust#101: small external invariants against heavy lines, reduction amplification

`zz_light_classify.rs` classifies the 80,000 lanes (20,000 random boxes of `zz_rand_light.rs`'s generator, ranks 0 to 3): route, status, tensor and per-slot error against 1024 bits, worst pinched binary64 master, normalized Gram determinants. `zz_issue_lanes.rs` part `lanes` runs the five lanes of the issue on every route. `zz_masters.rs` prints every pinched master of selected lanes.

## Run

Place the `.rs` files in `crates/iregi-rust/tests/` of huashengshao/TIRust at a573685 (oneloop cb60f3d). Environment: `source scripts/env.sh`, the Symbolica licence, `ulimit -s 65536`, `RUST_MIN_STACK=67108864`. Commands: `ZZ_POINTS=20000 ZZ_THREADS=12 ZZ_OUT=classify.txt cargo test -p iregi-rust --test zz_light_classify -- --nocapture` (about 25 min); `ZZ_PARTS=lanes ZZ_LANE_IDS=4726,15640,6668,18564,10505 cargo test -p iregi-rust --test zz_issue_lanes -- --nocapture`; `ZZ_DUMP_IDS=<ids>` prints exact inputs.

Probe sources written by Claude Code sessions for the 3 Dec 2026 defect filing; scratch tests, not part of either crate.
