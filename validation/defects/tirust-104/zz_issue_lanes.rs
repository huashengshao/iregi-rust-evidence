//! Scratch probe (not committed; huashengshao/TIRust main a573685, oneloop
//! cb60f3d). Lanes for the issues of the 3 Dec closure plan, on the default
//! facade, MadGraph's facade options and the raw direct engine, against the
//! direct engine at 1024 bits on the same inputs.
//! - `soft81`: the #81 box at binary64, double-double, 256, 512 and 1024 bits
//!   (OneLoop and native conventions), against oneloopmaster's
//!   tests/d0_infrared_relabelling.rs reference (the box scaled by 1e4 at
//!   mu^2 = 1e6, so here mu^2 = 100 and the values times 1e8).
//! - `f3`: #71 review finding 3, the hexagon with powers [1,1,1,2,2,1], its
//!   unit-power hexagon, and the two pentagons that contain the #81 box.
//! - `f1hex`: #71 review finding 1, the hexagon with line 2 tripled.
//! - `olm32f1`: oneloopmaster#32 follow-up 1 through TIRust: the collinear
//!   equal-mass box with the third leg turned by a small angle.
//! - `scan`: random collinear points with a tripled massless line (N = 5..7).
//! - `lanes`: fixed lanes of zz_light_classify (exact inputs) for TIRust #101,
//!   #102 and #104; ZZ_LANE_IDS selects lanes by id.
//! ZZ_PARTS selects parts (comma list, default soft81,f3,f1hex,olm32f1); ZZ_SCAN_N,
//! ZZ_SCAN_POINTS, ZZ_SCAN_SEED for the scan.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
use symbolica::domains::float::{Complex, DoubleFloat, Float, RealLike};

type C = Complex<f64>;

fn batch<T: symbolica::domains::float::SingleFloat>(values: Vec<Complex<T>>) -> KinematicsBatch<T> {
    KinematicsBatch { rows: 1, components: 1, values }
}

fn mg_options() -> EmbedderOptions {
    EmbedderOptions { method_choice: false, precision_tiers: true, tier_margin_bits: 0, double_double_headroom_bits: 26, ..EmbedderOptions::default() }
}

fn tensor_error(v: &[C], r: &[C]) -> f64 {
    if v.len() != r.len() { return f64::NAN; }
    if !v.iter().all(|z| z.re.is_finite() && z.im.is_finite()) { return f64::INFINITY; }
    let scale = r.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
    let worst = v.iter().zip(r).map(|(a, b)| (a.re - b.re).hypot(a.im - b.im)).fold(0.0, f64::max);
    if scale == 0.0 { worst } else { worst / scale }
}
fn slot_error(v: &[C], r: &[C]) -> f64 {
    if v.len() != r.len() { return f64::NAN; }
    if !v.iter().all(|z| z.re.is_finite() && z.im.is_finite()) { return f64::INFINITY; }
    (0..4).map(|slot| {
        let e: Vec<usize> = (slot..v.len()).step_by(4).collect();
        let scale = e.iter().map(|&k| r[k].re.hypot(r[k].im)).fold(0.0, f64::max);
        let worst = e.iter().map(|&k| (v[k].re - r[k].re).hypot(v[k].im - r[k].im)).fold(0.0, f64::max);
        if scale == 0.0 { worst } else { worst / scale }
    }).fold(0.0, f64::max)
}

fn to64<T: RealLike>(v: &[Complex<T>]) -> Vec<C> {
    v.iter().map(|z| C::new(z.re.to_f64(), z.im.to_f64())).collect()
}

fn run_float(settings: &ReductionSettings, values: &[C], bits: u32) -> (String, Option<Vec<C>>) {
    let mut w = DirectReductionPlan::new(settings.clone()).unwrap().workspace(Float::new(bits)).unwrap();
    w.set_stability_threshold(Float::with_val(bits, 2f64.powi(-((bits as i32 - 120).min(1000)))));
    let lifted = values.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
    match w.reduce_batch(&batch(lifted)) {
        Ok(r) => {
            let s = format!("{:?}", r.statuses[0]);
            (s, if r.statuses[0] == LaneStatus::Success { Some(to64(r.lane(0).unwrap())) } else { None })
        }
        Err(e) => (format!("Err({e:?})"), None),
    }
}
fn run_f64(settings: &ReductionSettings, values: &[C]) -> (String, Option<Vec<C>>) {
    let mut w = DirectReductionPlan::new(settings.clone()).unwrap().workspace(0.0f64).unwrap();
    match w.reduce_batch(&batch(values.to_vec())) {
        Ok(r) => (format!("{:?}", r.statuses[0]), if r.statuses[0] == LaneStatus::Success { Some(r.lane(0).unwrap().to_vec()) } else { None }),
        Err(e) => (format!("Err({e:?})"), None),
    }
}
fn run_dd(settings: &ReductionSettings, values: &[C]) -> (String, Option<Vec<C>>) {
    let mut w = DirectReductionPlan::new(settings.clone()).unwrap().workspace(DoubleFloat::from(0.0)).unwrap();
    let lifted = values.iter().map(|z| Complex::new(DoubleFloat::from(z.re), DoubleFloat::from(z.im))).collect();
    match w.reduce_batch(&batch(lifted)) {
        Ok(r) => (format!("{:?}", r.statuses[0]), if r.statuses[0] == LaneStatus::Success { Some(to64(r.lane(0).unwrap())) } else { None }),
        Err(e) => (format!("Err({e:?})"), None),
    }
}
fn run_facade(settings: &ReductionSettings, values: &[C], options: Option<EmbedderOptions>) -> (String, Option<Vec<C>>) {
    let plan = TensorReductionPlan::new(settings.clone()).unwrap();
    let mut f = match options {
        Some(o) => TensorWorkspace::new_embedded(&plan, 0.0f64, o).unwrap(),
        None => TensorWorkspace::new(&plan, 0.0f64).unwrap(),
    };
    match f.reduce_batch(&batch(values.to_vec())) {
        Ok(r) => {
            let route = f.last_lane_routes().map(|x| format!("{:?}", x[0])).unwrap_or("?".into());
            (format!("{route} {:?}", r.statuses[0]), if r.statuses[0] == LaneStatus::Success { Some(r.lane(0).unwrap().to_vec()) } else { None })
        }
        Err(e) => (format!("Err({e:?})"), None),
    }
}

fn fmt_slots(v: &[C]) -> String {
    v.iter().take(4).map(|z| format!("({:.17e},{:.17e})", z.re, z.im)).collect::<Vec<_>>().join(" ")
}
fn fmt_values(v: &[C]) -> String {
    v.iter().map(|z| if z.im == 0.0 { format!("{:?}", z.re) } else { format!("{:?}{:+?}i", z.re, z.im) }).collect::<Vec<_>>().join(", ")
}

/// Every route against 1024 bits; prints one line per route.
fn lane(tag: &str, settings: &ReductionSettings, values: &[C]) {
    let (rs, reference) = run_float(settings, values, 1024);
    println!("IL {tag} inputs [{}]", fmt_values(values));
    let Some(r) = reference else { println!("IL {tag} ref1024 {rs}"); return; };
    let (s2048, x2048) = run_float(settings, values, 2048);
    println!("IL {tag} ref1024 slots0-3 {} | 2048 {s2048} vs 1024 {:.1e}", fmt_slots(&r), x2048.map(|x| tensor_error(&x, &r)).unwrap_or(f64::NAN));
    let mut results = vec![
        ("facade-default", run_facade(settings, values, None)),
        ("facade-mg", run_facade(settings, values, Some(mg_options()))),
        ("direct64", run_f64(settings, values)),
        ("directDD", run_dd(settings, values)),
    ];
    for bits in [256u32, 512] { results.push((if bits == 256 { "direct256" } else { "direct512" }, run_float(settings, values, bits))); }
    for (name, (status, v)) in results {
        match v {
            Some(v) => println!("IL {tag} {name} {status} tensor {:.2e} slot {:.2e}", tensor_error(&v, &r), slot_error(&v, &r)),
            None => println!("IL {tag} {name} {status}"),
        }
    }
}

fn shifts_row(shifts: &[[f64; 4]], masses: &[f64], mu2: f64) -> Vec<C> {
    shifts.iter().flatten().chain(masses).chain([&mu2]).map(|&x| C::new(x, 0.0)).collect()
}
fn native(n: usize, rank: u16, powers: &[u16]) -> ReductionSettings {
    let mut s = ReductionSettings::new(n, rank);
    s.powers = powers.to_vec();
    s.scale_input = ScaleInput::MuSquared;
    s
}

fn soft81() {
    let shifts = [[0.0; 4], [-1.375, 1.0, 1.375, -0.375], [1.125, -0.125, 0.5, 1.0], [-4.5, -1.375, -1.75, 0.125]];
    let masses = [6.0, 2.328125, 0.0, 24.25];
    // oneloopmaster d0_infrared_relabelling.rs "three-masses-light-like-soft-channel" (x1e4, mu^2 1e6)
    let olm_finite = -3.68844815032443930075378605383714008e-10 * 1e8;
    let olm_single = -8.13642625824364612816020103648584122e-11 * 1e8;
    for (cname, conv) in [("oneloop", Convention::OneLoop), ("native", Convention::IregiNative)] {
        for mu2 in [100.0f64, 4.0] {
            let mut s = native(4, 0, &[1, 1, 1, 1]);
            s.convention = conv;
            let values = shifts_row(&shifts, &masses, mu2);
            let tag = format!("soft81 {cname} mu2={mu2}");
            println!("IL {tag} olm-reference finite {olm_finite:.17e} single {olm_single:.17e} (mu2 = 100 only)");
            let mut all = vec![("direct64", run_f64(&s, &values)), ("directDD", run_dd(&s, &values))];
            for bits in [256u32, 512, 1024, 2048] { all.push((["direct256", "direct512", "direct1024", "direct2048"][[256u32, 512, 1024, 2048].iter().position(|&b| b == bits).unwrap()], run_float(&s, &values, bits))); }
            all.push(("facade-default", run_facade(&s, &values, None)));
            all.push(("facade-mg", run_facade(&s, &values, Some(mg_options()))));
            for (name, (status, v)) in all {
                match v {
                    Some(v) => {
                        let rel = |a: C, b: f64| (a.re - b).hypot(a.im) / b.abs();
                        println!("IL {tag} {name} {status} slots {} | vs olm finite {:.2e} single {:.2e}", fmt_slots(&v), rel(v[3], olm_finite), rel(v[1], olm_single));
                    }
                    None => println!("IL {tag} {name} {status}"),
                }
            }
        }
    }
}

fn f3() {
    let shifts = [[0.0; 4], [-0.75, -3.125, -1.25, -2.375], [-2.875, -1.25, -1.75, -1.375], [-1.375, 1.0, 1.375, -0.375], [1.125, -0.125, 0.5, 1.0], [-4.5, -1.375, -1.75, 0.125]];
    let masses = [6.0, 4.5, 2.75, 2.328125, 0.0, 24.25];
    let powers = [1u16, 1, 1, 2, 2, 1];
    for (name, members) in [("hexagon", vec![0usize, 1, 2, 3, 4, 5]), ("pentagon01345", vec![0, 1, 3, 4, 5]), ("pentagon02345", vec![0, 2, 3, 4, 5])] {
        let sh: Vec<[f64; 4]> = members.iter().map(|&i| shifts[i]).collect();
        let ms: Vec<f64> = members.iter().map(|&i| masses[i]).collect();
        let pw: Vec<u16> = members.iter().map(|&i| powers[i]).collect();
        for unit in [false, true] {
            if unit && name != "hexagon" { continue; }
            let pw: Vec<u16> = if unit { vec![1; members.len()] } else { pw.clone() };
            for rank in 0..=3u16 {
                let s = native(members.len(), rank, &pw);
                lane(&format!("f3 {name} powers {pw:?} rank {rank}"), &s, &shifts_row(&sh, &ms, 4.0));
            }
        }
    }
}

fn f1hex() {
    let shifts = [[0.0; 4], [3.625, -3.875, 1.0, -0.5], [4.875, -3.625, -2.875, -0.875], [6.0, -4.625, -3.0, -1.375], [6.25, -4.5, 0.5, -5.25], [9.5, -7.75, 1.125, -8.25]];
    let masses = [0.0, 1.875, 0.0, 0.0, 4.75, 0.0];
    for rank in 0..=3u16 {
        lane(&format!("f1hex powers [1,1,3,1,1,1] rank {rank}"), &native(6, rank, &[1, 1, 3, 1, 1, 1]), &shifts_row(&shifts, &masses, 4.0));
        lane(&format!("f1hex powers [1,1,2,1,1,1] rank {rank}"), &native(6, rank, &[1, 1, 2, 1, 1, 1]), &shifts_row(&shifts, &masses, 4.0));
    }
}

/// oneloopmaster#32 follow-up 1 with real momenta: the box [13.5, 0, 0, 17,
/// 11.25, 0; 2, 1.5, 1.5, 1.5] has p2 = a n, p3 = b n (n lightlike). Turning
/// p3 to the exactly lightlike n' = (k^2 + 1, 2k, 0, k^2 - 1) / k^2 moves
/// s23 = 2 p2.p3 off zero by about 4 a b / k^2 (and p4^2 with it).
fn olm32f1() {
    let (a, b) = (-1.125f64, 2.875f64);
    for e in [0i32, 10, 15, 20, 26] {
        let n = [1.0, 0.0, 0.0, 1.0];
        let p1 = [7.25, 0.0, 0.0, 6.25]; // p1^2 = 13.5, p1.n = 1
        let p2 = n.map(|x| a * x);
        let p3 = if e == 0 { n.map(|x| b * x) } else {
            let k = 2f64.powi(e);
            let inv = 1.0 / (k * k);
            [b * (1.0 + inv), b * 2.0 / k, 0.0, b * (1.0 - inv)]
        };
        let add = |x: [f64; 4], y: [f64; 4]| [x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3]];
        let q = [[0.0; 4], p1, add(p1, p2), add(add(p1, p2), p3)];
        // invariants in exact dyadic arithmetic where possible
        let sqf = |x: [f64; 4]| x[0] * x[0] - x[1] * x[1] - x[2] * x[2] - x[3] * x[3];
        let sub = |x: [f64; 4], y: [f64; 4]| [x[0] - y[0], x[1] - y[1], x[2] - y[2], x[3] - y[3]];
        // s01 s02 s03 s12 s13 s23 (MadLoop order of the supplied invariants)
        let s01 = 13.5;
        let s02 = 11.25; // (p1 + p2)^2 exact
        let s03 = sqf(q[3]);
        let s12 = 0.0;
        let s13 = sqf(sub(q[3], q[1]));
        let s23 = 0.0;
        let masses = [2.0, 1.5, 1.5, 1.5];
        let inv = [s01, s02, s03, s12, s13, s23];
        let values: Vec<C> = q.iter().flatten().chain(&inv).chain(&masses).chain([&4.0]).map(|&x| C::new(x, 0.0)).collect();
        for rank in 0..=3u16 {
            let mut s = ReductionSettings::new(4, rank);
            s.convention = Convention::MadLoop;
            s.tensor_weights = TensorWeights::Components;
            s.invariants = InvariantInput::SuppliedInvariants;
            s.scale_input = ScaleInput::MuSquared;
            lane(&format!("olm32f1 madloop k=2^{e} s13={s13:e} s03={s03:e} rank {rank}"), &s, &values);
            // native convention, invariants from the shifts
            lane(&format!("olm32f1 native k=2^{e} rank {rank}"), &native(4, rank, &[1, 1, 1, 1]), &shifts_row(&q, &masses, 4.0));
        }
    }
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn dy(&mut self, max: f64) -> f64 { ((self.next() * 2.0 - 1.0) * max * 8.0).round() / 8.0 }
}

/// Random dyadic N-point lanes with a massless line `a` tripled whose massless
/// neighbour `a + 1` differs from it by an exactly lightlike dyadic vector.
/// Reference for the scan: the direct engine in double-double; lanes above
/// 1e-6 are re-checked against 1024 bits.
fn scan() {
    let n: usize = std::env::var("ZZ_SCAN_N").ok().and_then(|v| v.parse().ok()).unwrap_or(5);
    let points: usize = std::env::var("ZZ_SCAN_POINTS").ok().and_then(|v| v.parse().ok()).unwrap_or(200);
    let seed: u64 = std::env::var("ZZ_SCAN_SEED").ok().and_then(|v| v.parse().ok()).unwrap_or(0x5eed_0071);
    let mut rng = Rng(seed ^ (n as u64) << 32 | 1);
    let triples = [[3.0, 4.0, 0.0, 5.0], [5.0, 12.0, 0.0, 13.0], [8.0, 15.0, 0.0, 17.0], [1.0, 0.0, 0.0, 1.0]];
    let (mut served, mut bad, mut worst) = (0usize, 0usize, 0.0f64);
    for i in 0..points {
        let a = (rng.next() * n as f64) as usize % n;
        let b = (a + 1) % n;
        let mut shifts: Vec<[f64; 4]> = (0..n).map(|_| [rng.dy(6.0), rng.dy(6.0), rng.dy(6.0), rng.dy(6.0)]).collect();
        shifts[0] = [0.0; 4];
        let t = triples[(rng.next() * 4.0) as usize % 4];
        let (sx, sy, sz) = (if rng.next() < 0.5 { 1.0 } else { -1.0 }, if rng.next() < 0.5 { 1.0 } else { -1.0 }, if rng.next() < 0.5 { 1.0 } else { -1.0 });
        let lam = ((rng.next() * 8.0).floor() + 1.0) / 16.0;
        let perm = (rng.next() * 3.0) as usize % 3;
        let mut v = [t[3], 0.0, 0.0, 0.0];
        let spatial = [t[0] * sx, t[1] * sy, 0.0 * sz];
        v[1 + perm] = spatial[0];
        v[1 + (perm + 1) % 3] = spatial[1];
        let lv = v.map(|x| x * lam);
        if b == 0 {
            // keep shift 0 at the origin: move a instead
            shifts[a] = [-lv[0], -lv[1], -lv[2], -lv[3]];
        } else {
            shifts[b] = [shifts[a][0] + lv[0], shifts[a][1] + lv[1], shifts[a][2] + lv[2], shifts[a][3] + lv[3]];
        }
        let masses: Vec<f64> = (0..n).map(|k| if k == a || k == b { 0.0 } else if rng.next() < 0.4 { 0.0 } else { (rng.next() * 40.0).round() / 8.0 }).collect();
        let mut powers = vec![1u16; n];
        powers[a] = 3;
        let values = shifts_row(&shifts, &masses, 4.0);
        for rank in 0..=3u16 {
            let s = native(n, rank, &powers);
            let (fs, fv) = run_facade(&s, &values, Some(mg_options()));
            let Some(fv) = fv else { println!("SC n{n} i{i} rank {rank} facade-mg {fs}"); continue; };
            let (ds, dv) = run_dd(&s, &values);
            let Some(dv) = dv else { println!("SC n{n} i{i} rank {rank} facade-mg {fs} dd-ref {ds}"); continue; };
            served += 1;
            let e = tensor_error(&fv, &dv);
            worst = worst.max(e);
            if e > 1e-6 {
                bad += 1;
                let (rs, rv) = run_float(&s, &values, 1024);
                let e1024 = rv.as_ref().map(|r| tensor_error(&fv, r)).unwrap_or(f64::NAN);
                let (d64s, d64v) = run_f64(&s, &values);
                let e64 = match (&d64v, &rv) { (Some(x), Some(r)) => tensor_error(x, r), _ => f64::NAN };
                println!("SC n{n} i{i} rank {rank} BAD facade-mg {fs} vsDD {e:.2e} vs1024 {e1024:.2e} (ref {rs}) direct64 {d64s} {e64:.2e} powers {powers:?} inputs [{}]", fmt_values(&values));
            }
        }
    }
    println!("SC n{n} summary served {served} above1e-6 {bad} worst {worst:.2e}");
}

/// Lanes of the zz_light_classify set (20,000 random boxes with light lines
/// beside heavy ones), MadLoop convention, supplied invariants as the
/// generator rounds them, on every route against 1024 bits.
fn lanes() {
    #[allow(clippy::type_complexity)]
    let set: &[(&str, &[u16], [f64; 16], [f64; 6], [f64; 4], f64)] = &[
        ("4726 tau,t,tau,0", &[1, 2, 3],
         [0.0, 0.0, 0.0, 0.0, 2.221043513138875, 0.0, 0.0, 1.3324058267871224, 3.5534493399259977, 0.0, 0.0, 0.0, 1.3324058267871228, -1.2499357722827737, 0.0, -0.46148223413706957],
         [3.157729, 12.627002211420509, 0.0, 0.0, -3.990696872353896, 3.157729], [3.157729, 29929.0, 3.157729, 0.0], 29929.0),
        ("15640 0,tau,t,0", &[1, 2],
         [0.0, 0.0, 0.0, 0.0, 1.7771220627955235, 0.0, 0.0, 0.020828491894922176, 1.7979505546904442, 0.0, 0.0, 0.0, 0.869389890585314, -0.8367627604858136, 0.0, 0.23593826420507877],
         [3.157729, 3.232626197111676, 0.0, 0.0, 0.07753356498629912, 0.106386125071416], [0.0, 3.157729, 29929.0, 0.0], 29929.0),
        ("6668 c,Z,b,c", &[3],
         [0.0, 0.0, 0.0, 0.0, 5.574035871692692, 0.0, 0.0, 0.5215941858710831, 6.0956300575637625, 0.0, 0.0, 0.0, 3.0478150287818813, -1.0095420166366087, 0.0, 2.4535691077110484],
         [30.797815404182387, 37.1567057986748, 2.25, 0.0, 1.6300895651837548, 2.25], [2.25, 8315.251344, 22.090000000000003, 2.25], 8315.251344),
        ("18564 tau,tau,t,e", &[3],
         [0.0, 0.0, 0.0, 0.0, 17.36479451475356, 0.0, 0.0, 1.0680101774849775, 18.432804692238538, 0.0, 0.0, 0.0, 9.216402346119269, -7.331163464026975, 0.0, 5.585348195884367],
         [300.39544280040377, 339.76828882221105, 0.0, 0.0, -7.756005574899888, 0.0], [3.157729, 3.157729, 29929.0, 2.6112099999999997e-7], 29929.0),
        ("10505 0,t,e,H", &[3],
         [0.0, 0.0, 0.0, 0.0, 64.93257332607172, 0.0, 0.0, 63.769370018469985, 128.70194334658908, 0.0, 0.0, 0.0, 125.05324078325862, -3.371714084340507, 0.0, -1.3944800210523396],
         [149.70652619314234, 16564.190221188623, 15625.0, 2.6112099999999997e-7, -643.201152342243, 0.0], [0.0, 29929.0, 2.6112099999999997e-7, 15625.0], 29929.0),
        ("18796 0,Z,mu,0", &[0, 1, 2, 3],
         [0.0, 0.0, 0.0, 0.0, 1634.1924847025598, 0.0, 0.0, 1631.6463543655304, 3268.3849694051196, 0.0, 0.0, 0.0, 1634.1925646912605, -1475.105424444929, 0.0, -703.3127264834443],
         [8315.251344, 10682340.308233304, 0.5340317700144146, 8315.251344, -7627969.922465937, 0.0111640356], [0.0, 8315.251344, 0.0111640356, 0.0], 8315.251344),
        ("9938 e,0,e,H", &[1, 2, 3],
         [0.0, 0.0, 0.0, 0.0, 63.87078855102481, 0.0, 0.0, 63.87078854898068, 127.74157710000549, 0.0, 0.0, 0.0, 125.02899312589591, -1.9386063429168727, 0.0, -1.868402398448634],
         [2.6112099999999997e-7, 16317.910519996645, 15625.0, 0.0, -585.0734341535845, 0.10898974126994274], [2.6112099999999997e-7, 0.0, 2.6112099999999997e-7, 15625.0], 15625.0),
        ("2656 e,0,e,H", &[2, 3],
         [0.0, 0.0, 0.0, 0.0, 0.8146525323650292, 0.0, 0.0, 0.8146525323650292, 1.6293050647300584, 0.0, 0.0, 0.0, 0.6556938715489143, -0.22404488705423858, 0.0, -0.17213260554578455],
         [0.0, 2.65463499395502, 0.3501087078796772, 0.0, -0.9986731639683577, 0.8680930101804839], [2.6112099999999997e-7, 0.0, 2.6112099999999997e-7, 15625.0], 15625.0),
    ];
    let only = std::env::var("ZZ_LANE_IDS").ok();
    for (tag, ranks, q, inv, m2, mu2) in set {
        if let Some(o) = &only { if !o.split(',').any(|id| tag.starts_with(&format!("{id} "))) { continue; } }
        let values: Vec<C> = q.iter().chain(inv).chain(m2).chain([mu2]).map(|&x| C::new(x, 0.0)).collect();
        for &rank in *ranks {
            let mut s = ReductionSettings::new(4, rank);
            s.convention = Convention::MadLoop;
            s.tensor_weights = TensorWeights::Components;
            s.invariants = InvariantInput::SuppliedInvariants;
            s.scale_input = ScaleInput::MuSquared;
            lane(&format!("lanes {tag} rank {rank}"), &s, &values);
        }
    }
}

#[test]
fn zz_issue_lanes() {
    let parts = std::env::var("ZZ_PARTS").unwrap_or("soft81,f3,f1hex,olm32f1".into());
    let parts: Vec<String> = parts.split(',').map(|s| s.to_string()).collect();
    std::thread::Builder::new().stack_size(512 << 20).spawn(move || {
        for p in parts {
            match p.as_str() {
                "soft81" => soft81(),
                "f3" => f3(),
                "f1hex" => f1hex(),
                "olm32f1" => olm32f1(),
                "scan" => scan(),
                "lanes" => lanes(),
                other => panic!("unknown part {other}"),
            }
        }
    }).unwrap().join().unwrap();
}
