//! Scratch (not committed): D0 with two light lines opposite and all legs on the
//! heavy shell, double-double and Float at 128/192 bits against 1024, as the
//! light mass varies (oneloopmaster cb60f3d).
#![cfg(feature = "generated-evaluators")]
use oneloop::{NativeEvaluator, ScalarIntegral};
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

type C = Complex<f64>;

fn err(v: &[C], r: &[C]) -> f64 {
    let scale = r.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
    v.iter().zip(r).map(|(a, b)| (a.re - b.re).hypot(a.im - b.im)).fold(0.0, |w: f64, d| if d.is_nan() { f64::INFINITY } else { w.max(d) }) / scale
}

fn float(ev: &mut NativeEvaluator<Float>, bits: u32, point: &[f64]) -> Vec<C> {
    let h: Vec<Complex<Float>> = point.iter().map(|&x| Complex::new(Float::with_val(bits, x), Float::new(bits))).collect();
    let mut out = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
    ev.evaluate(&h, &mut out).unwrap();
    out.iter().map(|z| C::new(z.re.to_f64(), z.im.to_f64())).collect()
}

#[test]
fn zz_wm_etet() {
    std::thread::Builder::new()
        .stack_size(256 << 20)
        .spawn(|| {
            let f = ScalarIntegral::D0;
            let mut p1024 = NativeEvaluator::<Float>::with_binary_precision(f, 1024).unwrap();
            let mut p128 = NativeEvaluator::<Float>::with_binary_precision(f, 128).unwrap();
            let mut p192 = NativeEvaluator::<Float>::with_binary_precision(f, 192).unwrap();
            let mut dd = NativeEvaluator::<DoubleFloat>::new(f).unwrap();
            let mut b64 = NativeEvaluator::<f64>::new(f).unwrap();
            let mt = 173.0f64 * 173.0;
            for ml in [0.000511f64, 0.00511, 0.0511, 0.10566, 0.511, 1.777] {
                let m = ml * ml;
                for (s, t) in [(5.6e5, -1.2e5), (7.7e5, -2.0e4), (3.0e5, -9.0e4), (1.3e5, -500.0)] {
                    for (name, masses) in [("e t e t", [m, mt, m, mt]), ("e t t t", [m, mt, mt, mt])] {
                        let point = [mt, mt, mt, mt, s, t, masses[0], masses[1], masses[2], masses[3], mt];
                        let r = float(&mut p1024, 1024, &point);
                        let pc: Vec<C> = point.iter().map(|&x| C::new(x, 0.0)).collect();
                        let mut v = vec![C::new(0.0, 0.0); 3];
                        b64.evaluate(&pc, &mut v).unwrap();
                        let lifted: Vec<Complex<DoubleFloat>> = point.iter().map(|&x| Complex::new(DoubleFloat::from(x), DoubleFloat::from(0.0))).collect();
                        let mut w = vec![Complex::new(DoubleFloat::from(0.0), DoubleFloat::from(0.0)); 3];
                        dd.evaluate(&lifted, &mut w).unwrap();
                        let w: Vec<C> = w.iter().map(|z| C::new(z.re.to_f64(), z.im.to_f64())).collect();
                        println!(
                            "ET {name} ml {ml:<8} S/m {:.1e} s {s:e} t {t:e} | b64 {:.1e} dd {:.1e} f128 {:.1e} f192 {:.1e}",
                            7.7e5f64.max(s) / m, err(&v, &r), err(&w, &r), err(&float(&mut p128, 128, &point), &r), err(&float(&mut p192, 192, &point), &r)
                        );
                    }
                }
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
