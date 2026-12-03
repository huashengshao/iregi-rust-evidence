//! Scratch (not committed): every pinched master of selected random light-line
//! boxes, binary64 native kernels against the same kernels at 1024 bits.
//! ZZ_IDS = comma-separated point ids.
use oneloop::{NativeEvaluator, ScalarIntegral};
use symbolica::domains::float::{Complex, Float, RealLike};
type C<T> = Complex<T>;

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

fn eval_f64(family: ScalarIntegral, input: &[f64]) -> Vec<(f64, f64)> {
    let mut e = NativeEvaluator::<f64>::with_binary_precision(family, 53).unwrap();
    if family == ScalarIntegral::C0 { e.set_handwritten_negative_kallen_c0(true); }
    let x: Vec<C<f64>> = input.iter().map(|&v| C::new(v, 0.0)).collect();
    let mut out = vec![C::new(0.0, 0.0); 3];
    match e.evaluate(&x, &mut out) { Ok(()) => out.iter().map(|z| (z.re, z.im)).collect(), Err(_) => vec![(f64::NAN, f64::NAN); 3] }
}
fn eval_float(family: ScalarIntegral, input: &[f64]) -> Vec<(f64, f64)> {
    let bits = 1024;
    let mut e = NativeEvaluator::<Float>::with_binary_precision(family, bits).unwrap();
    if family == ScalarIntegral::C0 { e.set_handwritten_negative_kallen_c0(true); }
    let x: Vec<C<Float>> = input.iter().map(|&v| C::new(Float::with_val(bits, v), Float::with_val(bits, 0.0))).collect();
    let mut out = vec![C::new(Float::new(bits), Float::new(bits)); 3];
    match e.evaluate(&x, &mut out) { Ok(()) => out.iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect(), Err(_) => vec![(f64::NAN, f64::NAN); 3] }
}
fn rel(a: &[(f64, f64)], r: &[(f64, f64)]) -> f64 {
    let scale = r.iter().map(|z| z.0.hypot(z.1)).fold(0.0, f64::max);
    let worst = a.iter().zip(r).map(|(x, y)| (x.0 - y.0).hypot(x.1 - y.1)).fold(0.0, f64::max);
    if scale == 0.0 { worst } else { worst / scale }
}

#[test]
fn zz_masters() {
    let ids: Vec<u64> = std::env::var("ZZ_IDS").unwrap().split(',').map(|s| s.parse().unwrap()).collect();
    for id in ids {
        let (label, values) = point(id);
        let v: Vec<f64> = values.iter().map(|z| z.re).collect();
        // invariants s01 s02 s03 s12 s13 s23 at 16..22, masses 22..26, mu2 26
        let s = |i: usize, j: usize| -> f64 {
            let (i, j) = if i < j { (i, j) } else { (j, i) };
            let k = match (i, j) { (0, 1) => 0, (0, 2) => 1, (0, 3) => 2, (1, 2) => 3, (1, 3) => 4, (2, 3) => 5, _ => unreachable!() };
            v[16 + k]
        };
        let m = |i: usize| v[22 + i];
        let mu2 = v[26];
        for mask in 1u32..16 {
            let members: Vec<usize> = (0..4).filter(|&i| mask & (1 << i) != 0).collect();
            let (family, mut input): (ScalarIntegral, Vec<f64>) = match members.len() {
                1 => (ScalarIntegral::A0, vec![]),
                2 => (ScalarIntegral::B0, vec![s(members[0], members[1])]),
                3 => (ScalarIntegral::C0, vec![s(members[0], members[1]), s(members[1], members[2]), s(members[0], members[2])]),
                _ => (ScalarIntegral::D0, vec![s(0, 1), s(1, 2), s(2, 3), s(0, 3), s(0, 2), s(1, 3)]),
            };
            input.extend(members.iter().map(|&i| m(i)));
            input.push(mu2);
            let a = eval_f64(family, &input);
            let r = eval_float(family, &input);
            println!("MS {id} {:?} {:?} err {:.2e} val ({:.6e},{:.6e}) in {:?} | {label}", family, members, rel(&a, &r), a[0].0, a[0].1, input);
        }
    }
}
