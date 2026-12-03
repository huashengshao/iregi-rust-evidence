//! Scratch probe (not committed; huashengshao/TIRust main a573685, oneloop cb60f3d):
//! the random light-line boxes of zz_rand_light.rs (same generator and seeds),
//! ranks 0..3, MadGraph's facade options, against the direct engine at 1024 bits
//! on the same binary64 inputs. Per lane it prints the route, the status, two
//! error metrics (whole tensor: max |v - r| / max |r|; per Laurent slot: the
//! worst slot's max |v - r| over that slot's max |r|), the worst binary64
//! pinched master (oneloop NativeEvaluator<f64> against NativeEvaluator<Float>
//! at 1024 bits, every one of the 15 pinches), and the normalized Gram
//! determinants of the box and of its four triangles.
//! ZZ_POINTS (default 20000), ZZ_THREADS (default 16), ZZ_OUT (output file).
//! ZZ_DUMP_IDS=<id,id,...> prints those points' exact inputs and exits.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
use oneloop::{NativeEvaluator, ScalarIntegral};
use std::io::Write;
use symbolica::domains::float::{Complex, Float, RealLike};

fn settings(rank: u16) -> ReductionSettings {
    let mut settings = ReductionSettings::new(4, rank);
    settings.convention = Convention::MadLoop;
    settings.tensor_weights = TensorWeights::Components;
    settings.invariants = InvariantInput::SuppliedInvariants;
    settings.scale_input = ScaleInput::MuSquared;
    settings
}
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn pick<T: Copy>(&mut self, v: &[T]) -> T { v[((self.next() * v.len() as f64) as usize).min(v.len() - 1)] }
}

const LIGHT: [(&str, f64); 5] = [("e", 0.000511), ("mu", 0.10566), ("c", 1.5), ("tau", 1.777), ("b", 4.7)];
const HEAVY: [(&str, f64); 4] = [("W", 80.419002), ("Z", 91.188), ("H", 125.0), ("t", 173.0)];

/// (label, values) of point `index`.
fn point(index: u64) -> (String, Vec<Complex<f64>>) {
    let mut rng = Rng(0x9E3779B97F4A7C15 ^ (index.wrapping_mul(0xD1B54A32D192ED03) + 1));
    for _ in 0..4 { rng.next(); }
    let (mut names, mut masses) = (vec![""; 4], [0.0f64; 4]);
    loop {
        for i in 0..4 {
            let u = rng.next();
            let (n, m) = if u < 0.4 { rng.pick(&LIGHT) } else if u < 0.85 { rng.pick(&HEAVY) } else { ("0", 0.0) };
            names[i] = n;
            masses[i] = m * m;
        }
        let light = masses.iter().any(|&m| m > 0.0 && m < 25.0);
        let heavy = masses.iter().any(|&m| m > 25.0);
        if light && heavy { break; }
    }
    // Leg i joins line i and line i+1.
    let mut legs = [0.0f64; 4];
    let mut leg_names = vec![String::new(); 4];
    for i in 0..4 {
        let (a, b) = (masses[i], masses[(i + 1) % 4]);
        let u = rng.next();
        legs[i] = if u < 0.65 {
            leg_names[i] = "sh".into();
            if a.max(b) > 25.0 && rng.next() < 0.85 { a.max(b) } else if rng.next() < 0.5 { a } else { b }
        } else if u < 0.85 {
            leg_names[i] = "0".into();
            0.0
        } else {
            leg_names[i] = "r".into();
            let x = 10.0f64.powf(rng.next() * 5.0 - 1.0);
            x.min(9e4)
        };
    }
    let l = [legs[0], legs[1], legs[2], legs[3]];
    let thr = (l[0].sqrt() + l[1].sqrt()).max(l[2].sqrt() + l[3].sqrt()).max(1.0);
    let rs = if rng.next() < 0.7 {
        thr * (1.0 + 10.0f64.powf(rng.next() * 3.3 - 2.0))
    } else {
        thr * 1.01 * (3000.0 / (thr * 1.01)).max(1.0).powf(rng.next())
    };
    let s = rs * rs;
    let cos = rng.next() * 1.96 - 0.98;
    let e1 = (s + l[0] - l[1]) / (2.0 * rs);
    let k = (e1 * e1 - l[0]).max(0.0).sqrt();
    let e3 = (s + l[2] - l[3]) / (2.0 * rs);
    let k3 = (e3 * e3 - l[2]).max(0.0).sqrt();
    let sin = (1.0 - cos * cos).sqrt();
    let p1 = [e1, 0.0, 0.0, k];
    let p2 = [rs - e1, 0.0, 0.0, -k];
    let p3 = [e3, k3 * sin, 0.0, k3 * cos];
    let add = |a: [f64; 4], b: [f64; 4]| [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]];
    let sub = |a: [f64; 4], b: [f64; 4]| [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]];
    let q = [[0.0; 4], p1, add(p1, p2), sub(add(p1, p2), p3)];
    let square = |a: [f64; 4]| a[0] * a[0] - a[1] * a[1] - a[2] * a[2] - a[3] * a[3];
    let invariants = [l[0], s, l[3], l[1], square(sub(q[3], q[1])), l[2]];
    let mu2 = masses.iter().cloned().fold(1.0, f64::max);
    let values = q
        .iter()
        .flatten()
        .chain(&invariants)
        .chain(&masses)
        .chain([&mu2])
        .map(|&x| Complex::new(x, 0.0))
        .collect();
    let label = format!(
        "{}|{}|s={:.4e}|cos={:.3}",
        names.join(","),
        leg_names.join(","),
        s,
        cos
    );
    (label, values)
}

fn batch<T: symbolica::domains::float::SingleFloat>(values: Vec<Complex<T>>) -> KinematicsBatch<T> {
    KinematicsBatch { rows: 1, components: 1, values }
}

fn slot_error(values: &[(f64, f64)], reference: &[(f64, f64)]) -> f64 {
    if !values.iter().all(|z| z.0.is_finite() && z.1.is_finite()) { return f64::INFINITY; }
    (0..4)
        .map(|slot| {
            let entries: Vec<usize> = (slot..values.len()).step_by(4).collect();
            let scale = entries.iter().map(|&k| reference[k].0.hypot(reference[k].1)).fold(0.0, f64::max);
            let worst = entries.iter().map(|&k| (values[k].0 - reference[k].0).hypot(values[k].1 - reference[k].1)).fold(0.0, f64::max);
            if scale == 0.0 { worst } else { worst / scale }
        })
        .fold(0.0, f64::max)
}
fn tensor_error(values: &[(f64, f64)], reference: &[(f64, f64)]) -> f64 {
    if !values.iter().all(|z| z.0.is_finite() && z.1.is_finite()) { return f64::INFINITY; }
    let scale = reference.iter().map(|z| z.0.hypot(z.1)).fold(0.0, f64::max);
    let worst = values.iter().zip(reference).map(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1)).fold(0.0, f64::max);
    if scale == 0.0 { worst } else { worst / scale }
}

struct Masters {
    f: Vec<NativeEvaluator<f64>>,
    x: Vec<NativeEvaluator<Float>>,
}
const BITS: u32 = 1024;
impl Masters {
    fn new() -> Self {
        let fams = [ScalarIntegral::A0, ScalarIntegral::B0, ScalarIntegral::C0, ScalarIntegral::D0];
        let f = fams.iter().map(|&k| { let mut e = NativeEvaluator::<f64>::with_binary_precision(k, 53).unwrap(); if k == ScalarIntegral::C0 { e.set_handwritten_negative_kallen_c0(true); } e }).collect();
        let x = fams.iter().map(|&k| { let mut e = NativeEvaluator::<Float>::with_binary_precision(k, BITS).unwrap(); if k == ScalarIntegral::C0 { e.set_handwritten_negative_kallen_c0(true); } e }).collect();
        Masters { f, x }
    }
    /// Worst relative error of a binary64 pinched master, and its members.
    fn worst(&mut self, v: &[f64]) -> (f64, String) {
        let s = |i: usize, j: usize| -> f64 {
            let (i, j) = if i < j { (i, j) } else { (j, i) };
            let k = match (i, j) { (0, 1) => 0, (0, 2) => 1, (0, 3) => 2, (1, 2) => 3, (1, 3) => 4, (2, 3) => 5, _ => unreachable!() };
            v[16 + k]
        };
        let (m, mu2) = (|i: usize| v[22 + i], v[26]);
        let mut worst = (0.0f64, String::new());
        for mask in 1u32..16 {
            let members: Vec<usize> = (0..4).filter(|&i| mask & (1 << i) != 0).collect();
            let (fi, mut input): (usize, Vec<f64>) = match members.len() {
                1 => (0, vec![]),
                2 => (1, vec![s(members[0], members[1])]),
                3 => (2, vec![s(members[0], members[1]), s(members[1], members[2]), s(members[0], members[2])]),
                _ => (3, vec![s(0, 1), s(1, 2), s(2, 3), s(0, 3), s(0, 2), s(1, 3)]),
            };
            input.extend(members.iter().map(|&i| m(i)));
            input.push(mu2);
            let xf: Vec<Complex<f64>> = input.iter().map(|&q| Complex::new(q, 0.0)).collect();
            let mut of = vec![Complex::new(0.0, 0.0); 3];
            let a: Vec<(f64, f64)> = match self.f[fi].evaluate(&xf, &mut of) { Ok(()) => of.iter().map(|z| (z.re, z.im)).collect(), Err(_) => vec![(f64::NAN, f64::NAN); 3] };
            let xx: Vec<Complex<Float>> = input.iter().map(|&q| Complex::new(Float::with_val(BITS, q), Float::with_val(BITS, 0.0))).collect();
            let mut ox = vec![Complex::new(Float::new(BITS), Float::new(BITS)); 3];
            let r: Vec<(f64, f64)> = match self.x[fi].evaluate(&xx, &mut ox) { Ok(()) => ox.iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect(), Err(_) => continue };
            let e = { let e = tensor_error(&a, &r); if e.is_nan() { f64::INFINITY } else { e } };
            if e > worst.0 { worst = (e, format!("{}{:?}@{:?}", ["A0", "B0", "C0", "D0"][fi], members, input).replace(' ', "")); }
        }
        worst
    }
}

/// Normalized Gram determinants: box det G(q1, q2, q3) / max|G_ij|^3 and the
/// smallest triangle det over max|G_ij|^2, from the supplied invariants.
fn grams(v: &[f64]) -> (f64, f64) {
    let s = |i: usize, j: usize| -> f64 {
        if i == j { return 0.0; }
        let (i, j) = if i < j { (i, j) } else { (j, i) };
        let k = match (i, j) { (0, 1) => 0, (0, 2) => 1, (0, 3) => 2, (1, 2) => 3, (1, 3) => 4, (2, 3) => 5, _ => unreachable!() };
        v[16 + k]
    };
    // Gram of differences from base b: G_ij = (s_bi + s_bj - s_ij)/2
    let gram = |b: usize, others: &[usize]| -> Vec<Vec<f64>> {
        others.iter().map(|&i| others.iter().map(|&j| (s(b, i) + s(b, j) - s(i, j)) / 2.0).collect()).collect()
    };
    let g = gram(0, &[1, 2, 3]);
    let scale3 = g.iter().flatten().fold(0.0f64, |a, &x| a.max(x.abs()));
    let det3 = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    let mut tri = f64::INFINITY;
    for drop in 0..4 {
        let m: Vec<usize> = (0..4).filter(|&k| k != drop).collect();
        let g2 = gram(m[0], &[m[1], m[2]]);
        let sc = g2.iter().flatten().fold(0.0f64, |a, &x| a.max(x.abs()));
        let d = (g2[0][0] * g2[1][1] - g2[0][1] * g2[1][0]) / (sc * sc);
        tri = tri.min(d.abs());
    }
    ((det3 / scale3.powi(3)).abs(), tri)
}

#[test]
fn zz_light_classify() {
    let points: u64 = std::env::var("ZZ_POINTS").ok().and_then(|v| v.parse().ok()).unwrap_or(20000);
    let threads: u64 = std::env::var("ZZ_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(16);
    if let Ok(ids) = std::env::var("ZZ_DUMP_IDS") {
        // Exact lane values (Rust's shortest round-trip form): 4 shifts x 4,
        // invariants (s01, s02, s03, s12, s13, s23), squared masses, mu^2.
        for id in ids.split(',').map(|s| s.parse::<u64>().unwrap()) {
            let (label, values) = point(id);
            let v: Vec<String> = values.iter().map(|z| format!("{:?}", z.re)).collect();
            println!("DUMP {id} {label} q0..q3 [{}] inv [{}] m2 [{}] mu2 {}", v[0..16].join(", "), v[16..22].join(", "), v[22..26].join(", "), v[26]);
        }
        return;
    }
    let out_path = std::env::var("ZZ_OUT").unwrap();
    let options = EmbedderOptions { method_choice: false, precision_tiers: true, tier_margin_bits: 0, double_double_headroom_bits: 26, ..EmbedderOptions::default() };
    let start = std::time::Instant::now();
    let mut lines: Vec<(u64, String)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                let options = options.clone();
                scope.spawn(move || {
                    let plans: Vec<_> = (0..=3u16).map(|r| TensorReductionPlan::new(settings(r)).unwrap()).collect();
                    let mut facades: Vec<_> = plans.iter().map(|p| TensorWorkspace::new_embedded(p, 0.0f64, options.clone()).unwrap()).collect();
                    let mut refs: Vec<_> = (0..=3u16).map(|r| { let mut w = DirectReductionPlan::new(settings(r)).unwrap().workspace(Float::new(BITS)).unwrap(); w.set_stability_threshold(Float::with_val(BITS, 2f64.powi(-(BITS as i32 - 120)))); w }).collect();
                    let mut masters = Masters::new();
                    let mut out = Vec::new();
                    for index in (t..points).step_by(threads as usize) {
                        let (label, values) = point(index);
                        let v: Vec<f64> = values.iter().map(|z| z.re).collect();
                        let (mw, mwho) = masters.worst(&v);
                        let (gb, gt) = grams(&v);
                        for rank in 0..=3u16 {
                            let facade = &mut facades[rank as usize];
                            let result = facade.reduce_batch(&batch(values.clone())).unwrap();
                            let route = format!("{:?}", facade.last_lane_routes().unwrap()[0]);
                            let status = format!("{:?}", result.statuses[0]).split('(').next().unwrap().to_string();
                            let lifted = values.iter().map(|z| Complex::new(Float::with_val(BITS, z.re), Float::with_val(BITS, z.im))).collect();
                            let x = refs[rank as usize].reduce_batch(&batch(lifted)).ok();
                            let r: Option<Vec<(f64, f64)>> = x.and_then(|x| if x.statuses[0] == LaneStatus::Success { Some(x.lane(0).unwrap().iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect()) } else { None });
                            let (es, et) = match (&r, result.statuses[0] == LaneStatus::Success) {
                                (Some(r), true) => { let fv: Vec<(f64, f64)> = result.lane(0).unwrap().iter().map(|z| (z.re, z.im)).collect(); (format!("{:.2e}", slot_error(&fv, r)), format!("{:.2e}", tensor_error(&fv, r))) }
                                (None, _) => ("noref".into(), "noref".into()),
                                _ => ("-".into(), "-".into()),
                            };
                            out.push((index * 4 + rank as u64, format!("LC {index} rank {rank} route {route} status {status} err_tensor {et} err_slot {es} master {mw:.2e} {mwho} gram_box {gb:.2e} gram_tri {gt:.2e} {label}")));
                        }
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    lines.sort_by_key(|x| x.0);
    let mut f = std::io::BufWriter::new(std::fs::File::create(&out_path).unwrap());
    for (_, l) in &lines { writeln!(f, "{l}").unwrap(); }
    eprintln!("{} results in {:.1} s", lines.len(), start.elapsed().as_secs_f64());
}
