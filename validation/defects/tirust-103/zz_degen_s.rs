//! Scratch (not committed): rank-0 boxes with lines (e, H, e, 0) in four
//! labellings at degenerate shifts, MadGraph's facade options, binary64.
//! Family "co": two coincident shifts; reference from 1024-bit triangles
//! (partial fractions, or the mass derivative for two equal lines).
//! Family "fw": forward or backward 2 -> 2 (cos = +-1, planar shifts);
//! reference the 1024-bit direct engine with q3 moved off the plane by 2^-200.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
use symbolica::domains::float::{Complex, Float, RealLike};

const BITS: u32 = 1024;

fn settings(n: usize, rank: u16) -> ReductionSettings {
    let mut settings = ReductionSettings::new(n, rank);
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
}

fn batch<T: symbolica::domains::float::SingleFloat>(values: Vec<Complex<T>>) -> KinematicsBatch<T> {
    KinematicsBatch { rows: 1, components: 1, values }
}

fn square(a: &[f64; 4]) -> f64 { a[0] * a[0] - a[1] * a[1] - a[2] * a[2] - a[3] * a[3] }
fn sub(a: &[f64; 4], b: &[f64; 4]) -> [f64; 4] { [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]] }

/// Values for n shifts: q, invariants (i < j), masses, mu2.
fn values(q: &[[f64; 4]], inv: &[f64], masses: &[f64], mu2: f64) -> Vec<Complex<f64>> {
    q.iter().flatten().chain(inv).chain(masses).chain([&mu2]).map(|&x| Complex::new(x, 0.0)).collect()
}
fn invariants(q: &[[f64; 4]]) -> Vec<f64> {
    let mut out = Vec::new();
    for i in 0..q.len() {
        for j in i + 1..q.len() {
            out.push(square(&sub(&q[j], &q[i])));
        }
    }
    out
}

fn lift(values: &[Complex<f64>]) -> Vec<Complex<Float>> {
    values.iter().map(|z| Complex::new(Float::with_val(BITS, z.re), Float::with_val(BITS, z.im))).collect()
}

fn engine(n: usize, values: Vec<Complex<Float>>) -> Option<Vec<Complex<Float>>> {
    let mut w = DirectReductionPlan::new(settings(n, 0)).unwrap().workspace(Float::new(BITS)).unwrap();
    w.set_stability_threshold(Float::with_val(BITS, 2f64.powi(-(BITS as i32 - 120))));
    let r = w.reduce_batch(&batch(values)).ok()?;
    if r.statuses[0] != LaneStatus::Success { return None; }
    Some(r.lane(0).unwrap().to_vec())
}

/// Triangle on shifts `keep` of the box, masses given as Float.
fn triangle(q: &[[f64; 4]], keep: [usize; 3], masses: [Complex<Float>; 3], mu2: f64, scale: f64, targets: &[f64]) -> Option<Vec<Complex<Float>>> {
    let qs: Vec<[f64; 4]> = keep.iter().map(|&k| q[k]).collect();
    let mut inv = invariants(&qs);
    snap(&mut inv, scale, targets);
    let mut v = lift(&values(&qs, &inv, &[0.0; 3], mu2));
    // masses sit after 12 momentum components and 3 invariants
    for (k, m) in masses.into_iter().enumerate() {
        v[15 + k] = m;
    }
    engine(3, v)
}

fn error(values: &[Complex<f64>], reference: &[Complex<Float>]) -> f64 {
    let r: Vec<(f64, f64)> = reference.iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect();
    if values.len() != r.len() { return f64::NAN; }
    if !values.iter().all(|z| z.re.is_finite() && z.im.is_finite()) { return f64::INFINITY; }
    let scale = r.iter().map(|z| z.0.hypot(z.1)).fold(0.0, f64::max);
    let worst = values.iter().zip(&r).map(|(a, b)| (a.re - b.0).hypot(a.im - b.1)).fold(0.0, f64::max);
    if scale == 0.0 { worst } else { worst / scale }
}

fn fmt(v: &[Complex<f64>]) -> String {
    v.iter().map(|z| format!("({:.6e},{:.6e})", z.re, z.im)).collect::<Vec<_>>().join(" ")
}

#[test]
fn zz_degen_s() {
    let sq = |x: f64| x * x;
    let light: f64 = std::env::var("ZZ_LIGHT").map(|v| v.parse().unwrap()).unwrap_or(0.000511); let (me, mh) = (sq(light), sq(125.0));
    let base = [me, mh, me, 0.0];
    let options = EmbedderOptions {
        method_choice: false,
        precision_tiers: true,
        tier_margin_bits: 0,
        double_double_headroom_bits: 26,
        ..EmbedderOptions::default()
    };
    let plan = TensorReductionPlan::new(settings(4, 0)).unwrap();
    let mut facade = TensorWorkspace::new_embedded(&plan, 0.0f64, options).unwrap();
    let mut rng = Rng(0x1234_5678_9abc_def1);
    let pick_sq = |rng: &mut Rng| -> f64 {
        let u = rng.next();
        if u < 0.25 { 0.0 } else if u < 0.45 { mh } else if u < 0.6 { me } else { 10.0f64.powf(rng.next() * 6.0 - 1.0) * if rng.next() < 0.3 { -1.0 } else { 1.0 } }
    };
    let vec_with = |rng: &mut Rng, m2: f64| -> [f64; 4] {
        let k = 10.0f64.powf(rng.next() * 3.0);
        let c = rng.next() * 2.0 - 1.0;
        let s = (1.0 - c * c).sqrt();
        let phi = rng.next() * 6.283185307179586;
        let e = (k * k + m2).max(0.0).sqrt();
        [e, k * s * phi.cos(), k * s * phi.sin(), k * c]
    };
    for rot in 0..4 {
        let masses: Vec<f64> = (0..4).map(|i| base[(i + rot) % 4]).collect();
        let mu2 = 1.0f64.max(mh);
        // Family co: shifts i and j coincide.
        for i in 0..4 {
            for j in i + 1..4 {
                for _sample in 0..30 {
                    let others: Vec<usize> = (0..4).filter(|&k| k != j).collect(); // i, and two more
                    let mut q = [[0.0f64; 4]; 4];
                    let (b, c) = (others[1], others[2]);
                    let first = others[0];
                    q[first] = [0.0; 4];
                    let mb = pick_sq(&mut rng); q[b] = vec_with(&mut rng, mb);
                    let mc = pick_sq(&mut rng); q[c] = vec_with(&mut rng, mc);
                    q[j] = q[i];
                    let mut inv = invariants(&q);
                    let scale = inv.iter().fold(1.0f64, |a, &x| a.max(x.abs()));
                    snap(&mut inv, scale, &[0.0, me, mh]);
                    let v = values(&q, &inv, &masses, mu2);
                    let result = facade.reduce_batch(&batch(v.clone())).unwrap();
                    let route = facade.last_lane_routes().unwrap()[0];
                    let status = result.statuses[0].clone();
                    // reference: shifts without j, masses
                    let keep_i: [usize; 3] = [others[0], others[1], others[2]]; // contains i, drops j
                    let mf = |m: f64| Complex::new(Float::with_val(BITS, m), Float::with_val(BITS, 0.0));
                    let reference: Option<Vec<Complex<Float>>> = if masses[i] == masses[j] {
                        // derivative in the mass of line i
                        let pos = keep_i.iter().position(|&k| k == i).unwrap();
                        let h = Float::with_val(BITS, masses[i].max(1e-300)) * Float::with_val(BITS, 2f64.powi(-300));
                        let mut plus: [Complex<Float>; 3] = [mf(masses[keep_i[0]]), mf(masses[keep_i[1]]), mf(masses[keep_i[2]])];
                        let mut minus = plus.clone();
                        plus[pos].re = plus[pos].re.clone() + &h;
                        minus[pos].re = minus[pos].re.clone() - &h;
                        match (triangle(&q, keep_i, plus, mu2, scale, &[0.0, me, mh]), triangle(&q, keep_i, minus, mu2, scale, &[0.0, me, mh])) {
                            (Some(a), Some(b)) => {
                                let two_h = Complex::new(h.clone() * Float::with_val(BITS, 2.0), Float::with_val(BITS, 0.0));
                                Some(a.iter().zip(&b).map(|(x, y)| (x.clone() - y) / &two_h).collect())
                            }
                            _ => None,
                        }
                    } else {
                        // 1/(Di Dj) = (1/Di - 1/Dj)/(mi - mj): drop j, minus drop i
                        let mut keep_j = keep_i;
                        let pos = keep_j.iter().position(|&k| k == i).unwrap();
                        keep_j[pos] = j;
                        let ma = [mf(masses[keep_i[0]]), mf(masses[keep_i[1]]), mf(masses[keep_i[2]])];
                        let mb = [mf(masses[keep_j[0]]), mf(masses[keep_j[1]]), mf(masses[keep_j[2]])];
                        let d = mf(masses[i] - masses[j]);
                        match (triangle(&q, keep_i, ma, mu2, scale, &[0.0, me, mh]), triangle(&q, keep_j, mb, mu2, scale, &[0.0, me, mh])) {
                            (Some(a), Some(b)) => Some(a.iter().zip(&b).map(|(x, y)| (x.clone() - y) / &d).collect()),
                            _ => None,
                        }
                    };
                    let engine_ref = engine(4, lift(&v));
                    let e = match (&reference, status == LaneStatus::Success) {
                        (Some(r), true) => format!("{:.2e}", error(result.lane(0).unwrap(), r)),
                        (None, _) => "noref".into(),
                        _ => "-".into(),
                    };
                    let ee = match (&reference, &engine_ref) {
                        (Some(r), Some(x)) => {
                            let xv: Vec<Complex<f64>> = x.iter().map(|z| Complex::new(z.re.to_f64(), z.im.to_f64())).collect();
                            format!("{:.2e}", error(&xv, r))
                        }
                        _ => "noref".into(),
                    };
                    let shown = if status == LaneStatus::Success { fmt(result.lane(0).unwrap()) } else { String::new() };
                    println!(
                        "DG co rot {rot} masses {:?} pair {i}{j} route {route:?} status {status:?} err {e} engine1024_err {ee} inv {:?} val {shown}",
                        masses.iter().map(|m| format!("{m:.3e}")).collect::<Vec<_>>(),
                        inv.iter().map(|x| format!("{x:.4e}")).collect::<Vec<_>>()
                    );
                    if let (Ok(t), Some(r), true) = (std::env::var("ZZ_EXACT_ABOVE"), &reference, status == LaneStatus::Success) {
                        let x = error(result.lane(0).unwrap(), r);
                        if x > t.parse::<f64>().unwrap() {
                            println!("DGX co rot {rot} pair {i}{j} err {x:.3e} values [{}]", v.iter().map(|z| format!("{:?}", z.re)).collect::<Vec<_>>().join(", "));
                        }
                    }
                }
            }
        }
        // Family fw: forward or backward, legs on shells or random.
        for _sample in 0..0 {
            let mut l = [0.0f64; 4];
            for k in 0..4 {
                let u = rng.next();
                l[k] = if u < 0.5 { masses[k].max(masses[(k + 1) % 4]) } else if u < 0.7 { 0.0 } else if u < 0.8 { masses[k].min(masses[(k + 1) % 4]) } else { 10.0f64.powf(rng.next() * 4.0) };
            }
            let thr = (l[0].sqrt() + l[1].sqrt()).max(l[2].sqrt() + l[3].sqrt()).max(1.0);
            let rs = thr * (1.0 + 10.0f64.powf(rng.next() * 3.0 - 2.0));
            let s = rs * rs;
            let cos: f64 = if rng.next() < 0.5 { 1.0 } else { -1.0 };
            let e1 = (s + l[0] - l[1]) / (2.0 * rs);
            let k = (e1 * e1 - l[0]).max(0.0).sqrt();
            let e3 = (s + l[2] - l[3]) / (2.0 * rs);
            let k3 = (e3 * e3 - l[2]).max(0.0).sqrt();
            let p1 = [e1, 0.0, 0.0, k];
            let p2 = [rs - e1, 0.0, 0.0, -k];
            let p3 = [e3, 0.0, 0.0, k3 * cos];
            let q1 = p1;
            let q2 = [p1[0] + p2[0], 0.0, 0.0, p1[3] + p2[3]];
            let q3 = sub(&q2, &p3);
            let q = [[0.0; 4], q1, q2, q3];
            let inv = [l[0], s, l[3], l[1], square(&sub(&q3, &q1)), l[2]];
            let v = values(&q, &inv, &masses, mu2);
            let result = facade.reduce_batch(&batch(v.clone())).unwrap();
            let route = facade.last_lane_routes().unwrap()[0];
            let status = result.statuses[0].clone();
            let mut off = lift(&v);
            // q3 gets an x component 2^-200 * sqrt(s): invariants move by 2^-400 s.
            off[13] = Complex::new(Float::with_val(BITS, rs) * Float::with_val(BITS, 2f64.powi(-200)), Float::with_val(BITS, 0.0));
            let reference = engine(4, off);
            let engine_at = engine(4, lift(&v));
            let e = match (&reference, status == LaneStatus::Success) {
                (Some(r), true) => format!("{:.2e}", error(result.lane(0).unwrap(), r)),
                (None, _) => "noref".into(),
                _ => "-".into(),
            };
            let ee = match (&reference, &engine_at) {
                (Some(r), Some(x)) => {
                    let xv: Vec<Complex<f64>> = x.iter().map(|z| Complex::new(z.re.to_f64(), z.im.to_f64())).collect();
                    format!("{:.2e}", error(&xv, r))
                }
                _ => "noref".into(),
            };
            let shown = if status == LaneStatus::Success { fmt(result.lane(0).unwrap()) } else { String::new() };
            println!(
                "DG fw rot {rot} masses {:?} cos {cos} route {route:?} status {status:?} err {e} engine1024_err {ee} inv {:?} val {shown}",
                masses.iter().map(|m| format!("{m:.3e}")).collect::<Vec<_>>(),
                inv.iter().map(|x| format!("{x:.4e}")).collect::<Vec<_>>()
            );
        }
    }
}

/// Declares invariants that are within rounding of 0, m_e^2 or m_H^2 exactly on them.
fn snap(inv: &mut [f64], scale: f64, targets: &[f64]) {
    for x in inv.iter_mut() {
        let mut best: Option<(f64, f64)> = None;
        for &t in targets {
            let d = (*x - t).abs();
            if d < 1e-12 * scale && best.map_or(true, |(bd, _)| d < bd) {
                best = Some((d, t));
            }
        }
        if let Some((_, t)) = best {
            *x = t;
        }
    }
}
