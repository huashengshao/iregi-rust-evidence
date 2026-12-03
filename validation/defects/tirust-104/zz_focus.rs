//! Scratch (not committed): per-slot errors of selected random light-line lanes,
//! facade (MadGraph options) and plain direct engine in binary64, against the
//! direct engine at 1024 bits. ZZ_IDS = comma-separated point ids.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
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

fn slots(values: &[(f64, f64)], reference: &[(f64, f64)]) -> String {
    (0..4)
        .map(|slot| {
            let entries: Vec<usize> = (slot..values.len()).step_by(4).collect();
            let scale = entries.iter().map(|&k| reference[k].0.hypot(reference[k].1)).fold(0.0, f64::max);
            let worst = entries
                .iter()
                .map(|&k| (values[k].0 - reference[k].0).hypot(values[k].1 - reference[k].1))
                .fold(0.0, f64::max);
            format!("s{slot}[scale {scale:.2e} abs {worst:.2e}]")
        })
        .collect::<Vec<_>>()
        .join(" ")
}

#[test]
fn zz_focus() {
    let ids: Vec<u64> = std::env::var("ZZ_IDS").unwrap().split(',').map(|s| s.parse().unwrap()).collect();
    let options = EmbedderOptions {
        method_choice: false,
        precision_tiers: true,
        tier_margin_bits: 0,
        double_double_headroom_bits: 26,
        ..EmbedderOptions::default()
    };
    let bits = 1024;
    for rank in 0..=3u16 {
        let plan = TensorReductionPlan::new(settings(rank)).unwrap();
        let mut facade = TensorWorkspace::new_embedded(&plan, 0.0f64, options.clone()).unwrap();
        let mut direct = DirectReductionPlan::new(settings(rank)).unwrap().workspace(0.0f64).unwrap();
        let mut reference = DirectReductionPlan::new(settings(rank)).unwrap().workspace(Float::new(bits)).unwrap();
        reference.set_stability_threshold(Float::with_val(bits, 2f64.powi(-(bits as i32 - 120))));
        for &id in &ids {
            let (label, values) = point(id);
            let r = facade.reduce_batch(&batch(values.clone())).unwrap();
            let route = facade.last_lane_routes().unwrap()[0];
            let fv: Vec<(f64, f64)> = r.lane(0).map(|l| l.iter().map(|z| (z.re, z.im)).collect()).unwrap_or_default();
            let d = direct.reduce_batch(&batch(values.clone())).unwrap();
            let dstatus = d.statuses[0].clone();
            let dv: Vec<(f64, f64)> = d.lane(0).map(|l| l.iter().map(|z| (z.re, z.im)).collect()).unwrap_or_default();
            let lifted = values.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
            let x = reference.reduce_batch(&batch(lifted)).unwrap();
            let rv: Vec<(f64, f64)> = x.lane(0).unwrap().iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect();
            println!("FO {id} rank {rank} facade {route:?} {} | direct {dstatus:?} {} | {label}",
                if fv.is_empty() { "-".into() } else { slots(&fv, &rv) },
                if dv.is_empty() { "-".into() } else { slots(&dv, &rv) });
        }
    }
}
