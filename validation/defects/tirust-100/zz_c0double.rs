//! Scratch (not committed): a triangle with two coincident shifts of equal
//! mass m (a doubled propagator) and a massless line, rank 0, binary64
//! facade (MadGraph options) and the direct engine at 53 and 1024 bits.
//! Exactly: Int 1/(D0^2 D2) = dB0(p^2; m, 0)/dm^2. On shell (p^2 = m^2) this
//! is IR divergent: m^2 dB0/dm^2 = -1 - p^2 dB0/dp^2 = (1/2)(1/eps_IR + ln(mu^2/m^2))
//! in the normalization where B0 = 1/eps_UV + ...; calibrated here with B0 itself.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
use symbolica::domains::float::{Complex, Float, RealLike};

fn settings(n: usize) -> ReductionSettings {
    let mut settings = ReductionSettings::new(n, 0);
    settings.convention = Convention::MadLoop;
    settings.tensor_weights = TensorWeights::Components;
    settings.invariants = InvariantInput::SuppliedInvariants;
    settings.scale_input = ScaleInput::MuSquared;
    settings
}
fn batch<T: symbolica::domains::float::SingleFloat>(values: Vec<Complex<T>>) -> KinematicsBatch<T> {
    KinematicsBatch { rows: 1, components: 1, values }
}
fn show(v: &[Complex<f64>]) -> String {
    v.iter().map(|z| format!("({:.10e},{:.3e})", z.re, z.im)).collect::<Vec<_>>().join(" ")
}
fn run(n: usize, values: Vec<Complex<f64>>, label: &str) {
    let options = EmbedderOptions {
        method_choice: false,
        precision_tiers: true,
        tier_margin_bits: 0,
        double_double_headroom_bits: 26,
        ..EmbedderOptions::default()
    };
    let plan = TensorReductionPlan::new(settings(n)).unwrap();
    let mut facade = TensorWorkspace::new_embedded(&plan, 0.0f64, options).unwrap();
    let r = facade.reduce_batch(&batch(values.clone())).unwrap();
    let route = facade.last_lane_routes().unwrap()[0];
    let f = r.lane(0).map(|l| show(l)).unwrap_or(format!("{:?}", r.statuses[0]));
    let mut d53 = DirectReductionPlan::new(settings(n)).unwrap().workspace(0.0f64).unwrap();
    let r53 = d53.reduce_batch(&batch(values.clone())).unwrap();
    let s53 = r53.lane(0).map(|l| show(l)).unwrap_or(format!("{:?}", r53.statuses[0]));
    let bits = 1024;
    let mut w = DirectReductionPlan::new(settings(n)).unwrap().workspace(Float::new(bits)).unwrap();
    w.set_stability_threshold(Float::with_val(bits, 2f64.powi(-(bits as i32 - 120))));
    let lifted = values.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
    let x = w.reduce_batch(&batch(lifted)).unwrap();
    let s1024 = if x.statuses[0] == LaneStatus::Success {
        show(&x.lane(0).unwrap().iter().map(|z| Complex::new(z.re.to_f64(), z.im.to_f64())).collect::<Vec<_>>())
    } else {
        format!("{:?}", x.statuses[0])
    };
    println!("CD {label}\n   facade {route:?}: {f}\n   direct53: {s53}\n   direct1024: {s1024}");
}

#[test]
fn zz_c0double() {
    let m2: f64 = 29929.0; // top
    let c = |x: f64| Complex::new(x, 0.0);
    for mu2 in [m2, 2.0 * m2] {
        // calibration: B0(0; m, m) = 1/eps - ln(m^2/mu^2)
        let p = [0.0, 0.0, 0.0, 0.0];
        let mut v: Vec<Complex<f64>> = [[0.0; 4], p].iter().flatten().map(|&x| c(x)).collect();
        v.extend([c(0.0), c(m2), c(m2), c(mu2)]);
        run(2, v, &format!("B0(0; m, m), mu2/m2 = {}", mu2 / m2));
        // doubled propagator, on shell: shifts q0 = q1 = 0, q2 = p with p^2 = m^2; masses (m, m, 0)
        for (name, p2) in [("on shell p2 = m2", m2), ("off shell p2 = 0.5 m2", 0.5 * m2), ("off shell p2 = 3 m2", 3.0 * m2)] {
            let k = 40.0f64;
            let p = [(k * k + p2).sqrt(), 0.0, 0.0, k];
            let mut v: Vec<Complex<f64>> = [[0.0; 4], [0.0; 4], p].iter().flatten().map(|&x| c(x)).collect();
            // invariants (s01, s02, s12), masses, mu2
            v.extend([c(0.0), c(p2), c(p2), c(m2), c(m2), c(0.0), c(mu2)]);
            run(3, v, &format!("C0 doubled m, massless line, {name}, mu2/m2 = {}", mu2 / m2));
        }
    }
}

fn run_bits(n: usize, values: &[Complex<f64>], bits: u32) -> String {
    let mut w = DirectReductionPlan::new(settings(n)).unwrap().workspace(Float::new(bits)).unwrap();
    w.set_stability_threshold(Float::with_val(bits, 2f64.powi(-((bits as i32 - 40).max(20)))));
    let lifted = values.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
    let x = w.reduce_batch(&batch(lifted)).unwrap();
    if x.statuses[0] == LaneStatus::Success {
        show(&x.lane(0).unwrap().iter().map(|z| Complex::new(z.re.to_f64(), z.im.to_f64())).collect::<Vec<_>>())
    } else {
        format!("{:?}", x.statuses[0])
    }
}

/// Box (m, H, m, 0) with q0 = q2: Int 1/(D0^2 D1 D3). Its IR pole (soft
/// massless line 3 on the m shell) is the doubled triangle's 1/(2 m^2)
/// divided by (s13 - mH^2).
#[test]
fn zz_box_doubled() {
    let c = |x: f64| Complex::new(x, 0.0);
    let mh2 = 15625.0f64;
    for m in [173.0f64, 4.7, 0.000511] {
        let m2 = m * m;
        for s13 in [2146.4f64, -8.0e4] {
            let q1 = [125.0, 0.0, 0.0, 0.0];
            let e3 = (mh2 + m2 - s13) / 2.0 / 125.0;
            let b = (e3 * e3 - m2).max(0.0).sqrt();
            let q3 = [e3, 0.0, 0.0, b];
            let sq = |a: [f64; 4]| a[0] * a[0] - a[1] * a[1] - a[2] * a[2] - a[3] * a[3];
            let d = |a: [f64; 4], b: [f64; 4]| [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]];
            let q = [[0.0; 4], q1, [0.0; 4], q3];
            let inv = [sq(q1), 0.0, sq(q3), sq(q1), sq(d(q3, q1)), sq(q3)];
            let mut v: Vec<Complex<f64>> = q.iter().flatten().map(|&x| c(x)).collect();
            v.extend(inv.iter().map(|&x| c(x)));
            v.extend([c(m2), c(mh2), c(m2), c(0.0), c(m2)]);
            let expected_pole = 1.0 / (2.0 * m2) / (inv[4] - mh2);
            println!("CDX m = {m} s13 = {s13:e} values [{}]", v.iter().map(|z| format!("{:?}", z.re)).collect::<Vec<_>>().join(", "));
            run(4, v.clone(), &format!("box (m,H,m,0) q0=q2, m = {m}, s13 = {:.4e}, s03 = {:.6e}: expected IR pole {expected_pole:.10e}", inv[4], inv[2]));
            for bits in [106u32, 128, 256] {
                println!("   direct{bits}: {}", run_bits(4, &v, bits));
            }
        }
    }
}
