//! Scratch probe (not committed), oneloopmaster cb60f3d (TIRust main a573685's
//! pin): the reviewers' reproducers of follow-ups left open on olm #32, #33,
//! #34 and #35, plus the two-massless-line C0 of TIRust #92, on every route.
//! Routes: native binary64 (hand-written and generated dispatch as the
//! evaluator picks), the binary64 Expression and SymJIT backends, native
//! DoubleFloat, native Float at 128/256/512/1024 bits. Reference: native Float
//! at 2048 bits, cross-checked against 1024 bits and, where the reviewer gave
//! one, against the reviewer's independent value (Feynman-parameter integral,
//! closed form or limit). Error: max over the three Laurent coefficients of
//! |v - r|, over the largest |r|.
//! Argument order: D0 (p1², p2², p3², p4², s12, s23, m0², m1², m2², m3², μ²),
//! C0 (p1², p2², p3², m0², m1², m2², μ²), with p1² between lines 0 and 1,
//! p2² between 1 and 2, p3² (C0) between 0 and 2.
//! Switches: ZZ_ONLY_EXTRA skips the built-in points; ZZ_POINTS="D0:a,b,...;C0:..."
//! adds points; ZZ_VS_REVIEWER scans #32 follow-ups 2 and 3 against the
//! reviewer's values instead of 2048 bits.
#![cfg(feature = "generated-evaluators")]
use oneloop::{EvaluationBackend, NativeEvaluator, ScalarIntegral, evaluate_with_backend};
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

type C = Complex<f64>;

fn c(x: f64) -> C {
    C::new(x, 0.0)
}

fn err(v: &[C], r: &[C]) -> f64 {
    let scale = r.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
    let worst = v.iter().zip(r).map(|(a, b)| {
        let d = (a.re - b.re).hypot(a.im - b.im);
        if d.is_nan() { f64::INFINITY } else { d }
    }).fold(0.0, f64::max);
    if scale == 0.0 { worst } else { worst / scale }
}

fn float(family: ScalarIntegral, bits: u32, p: &[C]) -> Option<Vec<C>> {
    let mut f = NativeEvaluator::<Float>::with_binary_precision(family, bits).ok()?;
    let h: Vec<Complex<Float>> = p.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
    let mut o = vec![Complex::new(Float::new(bits), Float::new(bits)); 3];
    f.evaluate(&h, &mut o).ok()?;
    Some(o.iter().map(|z| C::new(z.re.to_f64(), z.im.to_f64())).collect())
}

/// (route, value) on every route; None where the route returns an error.
fn routes(family: ScalarIntegral, p: &[C]) -> Vec<(String, Option<Vec<C>>)> {
    let mut out = vec![];
    let mut e = NativeEvaluator::<f64>::new(family).unwrap();
    let mut v = vec![c(0.0); 3];
    out.push(("native64".into(), e.evaluate(p, &mut v).ok().map(|_| v.clone())));
    for b in [EvaluationBackend::Expression, EvaluationBackend::SymJit] {
        let mut w = [c(0.0); 3];
        out.push((format!("{b:?}64"), evaluate_with_backend(family, p, &mut w, b).ok().map(|_| w.to_vec())));
    }
    let mut dd = NativeEvaluator::<DoubleFloat>::new(family).unwrap();
    let lifted: Vec<Complex<DoubleFloat>> = p.iter().map(|z| Complex::new(DoubleFloat::from(z.re), DoubleFloat::from(z.im))).collect();
    let mut w = vec![Complex::new(DoubleFloat::from(0.0), DoubleFloat::from(0.0)); 3];
    out.push(("dd".into(), dd.evaluate(&lifted, &mut w).ok().map(|_| w.iter().map(|z| C::new(z.re.to_f64(), z.im.to_f64())).collect())));
    for bits in [128u32, 256, 512, 1024] {
        out.push((format!("float{bits}"), float(family, bits, p)));
    }
    out
}

fn show(v: &[C]) -> String {
    v.iter().map(|z| format!("({:.17e},{:.17e})", z.re, z.im)).collect::<Vec<_>>().join(" ")
}

/// Prints every route's error against 2048 bits (and the reviewer's value).
fn report(tag: &str, family: ScalarIntegral, p: &[C], expected: Option<C>) {
    let r = float(family, 2048, p).expect("2048-bit reference");
    let r1024 = float(family, 1024, p);
    let agree = r1024.as_ref().map(|x| err(x, &r)).unwrap_or(f64::NAN);
    let given = expected.map(|e| (r[0].re - e.re).hypot(r[0].im - e.im) / e.re.hypot(e.im));
    let mut line = format!("RS {tag} | ref2048 {} | 1024vs2048 {agree:.1e}", show(&r));
    if let Some(g) = given {
        line += &format!(" | ref vs reviewer {g:.1e}");
    }
    for (name, v) in routes(family, p) {
        match v {
            Some(v) => line += &format!(" | {name} {:.1e} [{:.10e},{:.10e}]", err(&v, &r), v[0].re, v[0].im),
            None => line += &format!(" | {name} Err"),
        }
    }
    println!("{line}");
}

/// The 24 labellings of a box: pairwise invariants s_ij from
/// [p1², p2², p3², p4², s12, s23] (s01, s12, s23, s30, s02, s13), lines permuted.
fn labellings(inv: [C; 6], m: [C; 4], mu2: f64) -> Vec<(String, Vec<C>)> {
    let mut s = [[c(0.0); 4]; 4];
    let set = |s: &mut [[C; 4]; 4], i: usize, j: usize, v: C| { s[i][j] = v; s[j][i] = v; };
    set(&mut s, 0, 1, inv[0]);
    set(&mut s, 1, 2, inv[1]);
    set(&mut s, 2, 3, inv[2]);
    set(&mut s, 3, 0, inv[3]);
    set(&mut s, 0, 2, inv[4]);
    set(&mut s, 1, 3, inv[5]);
    let mut out = vec![];
    let mut perms = vec![];
    for a in 0..4 { for b in 0..4 { for cc in 0..4 { for d in 0..4 {
        let q = [a, b, cc, d];
        let mut seen = [false; 4];
        if q.iter().all(|&x| !std::mem::replace(&mut seen[x], true)) { perms.push(q); }
    }}}}
    for q in perms {
        let p = vec![s[q[0]][q[1]], s[q[1]][q[2]], s[q[2]][q[3]], s[q[3]][q[0]], s[q[0]][q[2]], s[q[1]][q[3]], m[q[0]], m[q[1]], m[q[2]], m[q[3]], c(mu2)];
        out.push((format!("{}{}{}{}", q[0], q[1], q[2], q[3]), p));
    }
    out
}

/// Counts per route how many of the 24 labellings are more than `tol` off.
fn labelling_scan(tag: &str, inv: [C; 6], m: [C; 4], mu2: f64, expected: Option<C>, tol: f64) {
    let base = labellings(inv, m, mu2);
    let r = match (expected, std::env::var("ZZ_VS_REVIEWER").is_ok()) {
        (Some(e), true) => vec![e, c(0.0), c(0.0)],
        _ => float(ScalarIntegral::D0, 2048, &base[0].1).expect("2048-bit reference"),
    };
    let mut names: Vec<String> = vec![];
    let mut bad: Vec<usize> = vec![];
    let mut worst: Vec<f64> = vec![];
    let mut r2048_spread = 0.0f64;
    for (label, p) in &base {
        if let Some(x) = float(ScalarIntegral::D0, 2048, p) { r2048_spread = r2048_spread.max(err(&x, &r)); } else { r2048_spread = f64::INFINITY; }
        for (k, (name, v)) in routes(ScalarIntegral::D0, p).into_iter().enumerate() {
            if names.len() <= k { names.push(name.clone()); bad.push(0); worst.push(0.0); }
            let e = v.map(|v| err(&v, &r)).unwrap_or(f64::INFINITY);
            if e > tol { bad[k] += 1; }
            worst[k] = worst[k].max(e);
            let _ = label;
        }
    }
    let given = expected.map(|e| (r[0].re - e.re).hypot(r[0].im - e.im) / e.re.hypot(e.im));
    let mut line = format!("LS {tag} | ref2048(0123) {} | 2048 spread over labellings {r2048_spread:.1e}", show(&r));
    if let Some(g) = given { line += &format!(" | ref vs reviewer {g:.1e}"); }
    for k in 0..names.len() { line += &format!(" | {} {}/24 >{tol:e}, worst {:.1e}", names[k], bad[k], worst[k]); }
    println!("{line}");
}

#[test]
fn zz_residuals() {
    std::thread::Builder::new().stack_size(256 << 20).spawn(|| {
        let d0 = ScalarIntegral::D0;
        let c0 = ScalarIntegral::C0;
        let sq = |x: f64| x * x;
        let (me, mmu, mb, mw, mz, mh, mt) = (sq(0.000511), sq(0.10566), sq(4.7), sq(80.419002), sq(91.188), sq(125.0), sq(173.0));
        let only_extra = std::env::var("ZZ_ONLY_EXTRA").is_ok();
        if !only_extra {

        // olm#32 follow-up 1: next to the collinear equal-mass class.
        for (name, p2) in [("2^-40", 2f64.powi(-40)), ("2^-48", 2f64.powi(-48)), ("2^-26", 2f64.powi(-26))] {
            let p: Vec<C> = [13.5, p2, 0.0, 17.0, 11.25, 0.0, 2.0, 1.5, 1.5, 1.5, 4.0].iter().map(|&x| c(x)).collect();
            let expected = if name == "2^-40" { Some(C::new(-0.028791010173518720, -0.014676751094656164)) } else { None };
            report(&format!("olm32-f1 p2={name}"), d0, &p, expected);
        }
        labelling_scan("olm32-f1 p2=2^-40", [c(13.5), c(2f64.powi(-40)), c(0.0), c(17.0), c(11.25), c(0.0)], [c(2.0), c(1.5), c(1.5), c(1.5)], 4.0,
            Some(C::new(-0.028791010173518720, -0.014676751094656164)), 1e-6);
        // olm#32 follow-up 2: two L at the pseudo branch point.
        labelling_scan("olm32-f2", [c(2.0), c(1.0), c(4.0), c(16.0), c(4.0), c(9.0)], [c(1.0), c(4.0), c(9.0), c(25.0)], 4.0,
            Some(C::new(5.8549944197583287663e-3, 0.0)), 1e-6);
        // olm#32 follow-up 3: complex fourth line, unequal triangle masses.
        labelling_scan("olm32-f3", [c(-3.5), c(1.0), c(1.0), c(-7.0), c(-1.25), c(4.0)], [C::new(2.0, -0.125), c(1.0), c(4.0), c(9.0)], 4.0,
            Some(C::new(1.27583707700956064e-2, 2.34674293438713e-4)), 1e-6);

        // olm#33 follow-up 3: native binary64 C0 at rho 0.01..0.07, spread masses.
        report("olm33-f3a", c0, &[200099.9501250875, 200099.9501250875, 0.0, 8000.0, 8e6, 0.008, 1.0].map(c), Some(c(-8.8166515542600e-7)));
        report("olm33-f3b", c0, &[480.00000000000017, 480.00000000000017, 0.0, 8000.0, 16000.0, 8e-12, 1.0].map(c), Some(c(-8.768111836498594e-5)));

        // olm#34 remark 4: Float at the Coulomb triangle next to threshold.
        for m in [172.5f64, 172.76, 173.0, 80.377, 80.419002, 4.7, 4.18, 1.27, 1.5, 0.10566] {
            let m2 = m * m;
            for eps in [1e-6f64, 1e-9, 1e-12, 2f64.powi(-40)] {
                let p = [4.0 * m2, m2 * (1.0 + eps), m2 * (1.0 + eps), m2, m2, 0.0, m2].map(c);
                report(&format!("olm34-r4 m={m} eps={eps:e}"), c0, &p, None);
            }
        }
        // olm#34 remark 3: boxes with the same gluon exchanged exactly at threshold.
        for m in [172.5f64, 172.76, 173.0, 80.377, 80.419002, 4.7, 4.18, 1.27, 1.5, 0.10566] {
            let m2 = m * m;
            // gg -> QQbar at threshold: lines (Q, g, Q, Q), gluon legs, t = -m^2
            report(&format!("olm34-r3 ggQQ m={m}"), d0, &[m2, m2, 0.0, 0.0, 4.0 * m2, -m2, m2, 0.0, m2, m2, m2].map(c), None);
            // generic t
            report(&format!("olm34-r3 ggQQ-t m={m}"), d0, &[m2, m2, 0.0, 0.0, 4.0 * m2, -0.37 * m2, m2, 0.0, m2, m2, m2].map(c), None);
            // lines (Q, g, Q, g), all legs on the Q shell
            report(&format!("olm34-r3 QgQg m={m}"), d0, &[m2, m2, m2, m2, 4.0 * m2, -0.37 * m2, m2, 0.0, m2, 0.0, m2].map(c), None);
        }

        // olm#35 remark 1: high-energy double-double.
        report("olm35-r1", d0, &[mw, mw, mw, mw, 7.7e8, -1.2e7, me, mw, me, mw, mw].map(c), None);
        // olm#35 remark 3: native C0 on the light line's own shell.
        report("olm35-r3", c0, &[mt, 0.0, mt, mw, me, mt, mt].map(c), None);
        // olm#35 merge remark 1: both channels exactly zero, two pairs of equal legs.
        report("olm35-m1", d0, &[mb, mb, mz, mz, 0.0, 0.0, me, mb, mh, mz, mz].map(c), Some(c(4.797e-7)));
        // TIRust #92 remark 1 (e, 0, e, H boxes): the double-double D0 of lanes 9938 and 18238.
        report("tirust92-eHe0 9938", d0, &[2.6112099999999997e-7, 0.0, 0.10898974126994274, 15625.0, 16317.910519996645, -585.0734341535845, 2.6112099999999997e-7, 0.0, 2.6112099999999997e-7, 15625.0, 15625.0].map(c), None);
        report("tirust92-eHe0 18238", d0, &[0.0, 0.0, 15625.0, 2382.024409652801, 153030.0793349841, -62500.54679495443, 2.6112099999999997e-7, 0.0, 2.6112099999999997e-7, 15625.0, 15625.0].map(c), None);
        }
        let _ = (mmu, mh);
        if std::env::var("ZZ_VS_REVIEWER").is_ok() {
            labelling_scan("olm32-f2 vs reviewer", [c(2.0), c(1.0), c(4.0), c(16.0), c(4.0), c(9.0)], [c(1.0), c(4.0), c(9.0), c(25.0)], 4.0, Some(C::new(5.8549944197583287663e-3, 0.0)), 1e-6);
            labelling_scan("olm32-f3 vs reviewer", [c(-3.5), c(1.0), c(1.0), c(-7.0), c(-1.25), c(4.0)], [C::new(2.0, -0.125), c(1.0), c(4.0), c(9.0)], 4.0, Some(C::new(1.27583707700956064e-2, 2.34674293438713e-4)), 1e-6);
        }
        // Extra points from the environment: ZZ_POINTS="D0:a,b,...;C0:a,b,..."
        if let Ok(spec) = std::env::var("ZZ_POINTS") {
            for (k, item) in spec.split(';').filter(|s| !s.is_empty()).enumerate() {
                let (fam, vals) = item.split_once(':').unwrap();
                let p: Vec<C> = vals.split(',').map(|x| c(x.trim().parse().unwrap())).collect();
                let family = match fam { "B0" => ScalarIntegral::B0, "C0" => c0, _ => d0 };
                report(&format!("extra{k} {fam}"), family, &p, None);
            }
        }
    }).unwrap().join().unwrap();
}
