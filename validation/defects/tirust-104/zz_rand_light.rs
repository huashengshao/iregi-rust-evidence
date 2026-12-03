//! Scratch (not committed): random binary64 boxes with light lines beside heavy
//! ones, ranks 0..3, MadGraph's facade options. Phase "old" stores routes and
//! values; phase "new" compares routes and computes both errors against the
//! direct engine at 1024 bits on the same binary64 inputs.
//! ZZ_PHASE=old|new, ZZ_DIR=<output folder>, ZZ_POINTS, ZZ_THREADS.
use iregi_rust::{
    Convention, DirectReductionPlan, EmbedderOptions, InvariantInput, KinematicsBatch, LaneStatus,
    ReductionSettings, ScaleInput, TensorReductionPlan, TensorWeights, TensorWorkspace,
};
use std::io::{BufRead, Read, Write};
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

fn reference(workspace: &mut iregi_rust::DirectWorkspace<Float>, values: &[Complex<f64>]) -> Option<Vec<(f64, f64)>> {
    let bits = 1024;
    let lifted = values.iter().map(|z| Complex::new(Float::with_val(bits, z.re), Float::with_val(bits, z.im))).collect();
    let result = workspace.reduce_batch(&batch(lifted)).ok()?;
    if result.statuses[0] != LaneStatus::Success { return None; }
    Some(result.lane(0).unwrap().iter().map(|z| (z.re.to_f64(), z.im.to_f64())).collect())
}

fn error(values: &[(f64, f64)], reference: &[(f64, f64)]) -> f64 {
    if values.len() != reference.len() { return f64::NAN; }
    if !values.iter().all(|z| z.0.is_finite() && z.1.is_finite()) { return f64::INFINITY; }
    (0..4)
        .map(|slot| {
            let entries: Vec<usize> = (slot..values.len()).step_by(4).collect();
            let scale = entries.iter().map(|&k| reference[k].0.hypot(reference[k].1)).fold(0.0, f64::max);
            let worst = entries
                .iter()
                .map(|&k| (values[k].0 - reference[k].0).hypot(values[k].1 - reference[k].1))
                .fold(0.0, f64::max);
            if scale == 0.0 { worst } else { worst / scale }
        })
        .fold(0.0, f64::max)
}

struct Row {
    id: u64,
    label: String,
    route: String,
    status: String,
    values: Vec<(f64, f64)>,
}

fn run_facade(points: u64, threads: u64) -> Vec<Row> {
    let options = EmbedderOptions {
        method_choice: false,
        precision_tiers: true,
        tier_margin_bits: 0,
        double_double_headroom_bits: 26,
        ..EmbedderOptions::default()
    };
    let mut rows: Vec<Row> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                let options = options.clone();
                scope.spawn(move || {
                    let mut out = Vec::new();
                    let plans: Vec<_> = (0..=3u16).map(|r| TensorReductionPlan::new(settings(r)).unwrap()).collect();
                    let mut facades: Vec<_> = plans
                        .iter()
                        .map(|p| TensorWorkspace::new_embedded(p, 0.0f64, options.clone()).unwrap())
                        .collect();
                    for index in (t..points).step_by(threads as usize) {
                        let (label, values) = point(index);
                        for rank in 0..=3u16 {
                            let facade = &mut facades[rank as usize];
                            let result = facade.reduce_batch(&batch(values.clone())).unwrap();
                            let route = format!("{:?}", facade.last_lane_routes().unwrap()[0]);
                            let status = result.statuses[0].clone();
                            let vals = if status == LaneStatus::Success {
                                result.lane(0).unwrap().iter().map(|z| (z.re, z.im)).collect()
                            } else {
                                Vec::new()
                            };
                            out.push(Row {
                                id: index * 4 + rank as u64,
                                label: label.clone(),
                                route,
                                status: format!("{status:?}").split('(').next().unwrap().to_string(),
                                values: vals,
                            });
                        }
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    rows.sort_by_key(|r| r.id);
    rows
}

#[test]
fn zz_rand_light() {
    let phase = std::env::var("ZZ_PHASE").unwrap();
    let dir = std::path::PathBuf::from(std::env::var("ZZ_DIR").unwrap());
    let points: u64 = std::env::var("ZZ_POINTS").ok().and_then(|v| v.parse().ok()).unwrap_or(5000);
    let threads: u64 = std::env::var("ZZ_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    let start = std::time::Instant::now();
    let rows = run_facade(points, threads);
    eprintln!("facade {} results in {:.1} s", rows.len(), start.elapsed().as_secs_f64());
    if phase == "old" {
        let mut text = std::io::BufWriter::new(std::fs::File::create(dir.join("old.txt")).unwrap());
        let mut bin = std::io::BufWriter::new(std::fs::File::create(dir.join("old.bin")).unwrap());
        for r in &rows {
            writeln!(text, "{} {} {} {}", r.id, r.route, r.status, r.label).unwrap();
            bin.write_all(&(r.values.len() as u32).to_le_bytes()).unwrap();
            for (a, b) in &r.values {
                bin.write_all(&a.to_bits().to_le_bytes()).unwrap();
                bin.write_all(&b.to_bits().to_le_bytes()).unwrap();
            }
        }
        return;
    }
    // Phase new: read the old rows.
    let old_text: Vec<(String, String)> = std::io::BufReader::new(std::fs::File::open(dir.join("old.txt")).unwrap())
        .lines()
        .map(|l| {
            let l = l.unwrap();
            let f: Vec<&str> = l.splitn(4, ' ').collect();
            (f[1].to_string(), f[2].to_string())
        })
        .collect();
    let mut bytes = Vec::new();
    std::fs::File::open(dir.join("old.bin")).unwrap().read_to_end(&mut bytes).unwrap();
    let mut at = 0usize;
    let mut old_values = Vec::new();
    let take = |at: &mut usize, n: usize| {
        let s = &bytes[*at..*at + n];
        *at += n;
        s
    };
    for _ in 0..rows.len() {
        let n = u32::from_le_bytes(take(&mut at, 4).try_into().unwrap()) as usize;
        let mut v = Vec::with_capacity(n);
        for _ in 0..n {
            let a = f64::from_bits(u64::from_le_bytes(take(&mut at, 8).try_into().unwrap()));
            let b = f64::from_bits(u64::from_le_bytes(take(&mut at, 8).try_into().unwrap()));
            v.push((a, b));
        }
        old_values.push(v);
    }
    assert_eq!(old_text.len(), rows.len());
    // References for every row, in parallel.
    let start = std::time::Instant::now();
    let lines: Vec<String> = std::thread::scope(|scope| {
        let rows = &rows;
        let old_text = &old_text;
        let old_values = &old_values;
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                scope.spawn(move || {
                    let bits = 1024;
                    let mut workspaces: Vec<_> = (0..=3u16)
                        .map(|r| {
                            let mut w = DirectReductionPlan::new(settings(r)).unwrap().workspace(Float::new(bits)).unwrap();
                            w.set_stability_threshold(Float::with_val(bits, 2f64.powi(-(bits as i32 - 120))));
                            w
                        })
                        .collect();
                    let mut out = Vec::new();
                    for k in (t as usize..rows.len()).step_by(threads as usize) {
                        let r = &rows[k];
                        let rank = (r.id % 4) as usize;
                        let (_, values) = point(r.id / 4);
                        let reference = reference(&mut workspaces[rank], &values);
                        let (eo, en) = match &reference {
                            Some(x) => (
                                if old_values[k].is_empty() { "-".to_string() } else { format!("{:.2e}", error(&old_values[k], x)) },
                                if r.values.is_empty() { "-".to_string() } else { format!("{:.2e}", error(&r.values, x)) },
                            ),
                            None => ("noref".into(), "noref".into()),
                        };
                        let same = old_values[k] == r.values;
                        out.push((
                            r.id,
                            format!(
                                "RL {} rank {} old {} {} new {} {} same {} err_old {} err_new {} {}",
                                r.id / 4,
                                rank,
                                old_text[k].0,
                                old_text[k].1,
                                r.route,
                                r.status,
                                same,
                                eo,
                                en,
                                r.label
                            ),
                        ));
                    }
                    out
                })
            })
            .collect();
        let mut all: Vec<(u64, String)> = handles.into_iter().flat_map(|h| h.join().unwrap()).collect();
        all.sort_by_key(|x| x.0);
        all.into_iter().map(|x| x.1).collect()
    });
    eprintln!("references in {:.1} s", start.elapsed().as_secs_f64());
    let mut out = std::io::BufWriter::new(std::fs::File::create(dir.join("compare.txt")).unwrap());
    for l in lines {
        writeln!(out, "{l}").unwrap();
    }
}
