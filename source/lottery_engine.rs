// Lottery Integrity Lab - Native Statistics Engine (Rust)  v1.0
// License: Educational & Non-Commercial Use Only.
// ALL statistical computation lives here and is called from R through the .C() ABI:
// special functions (normal, Student-t), exact gap laws, Monte Carlo tests, CLT/t/bootstrap,
// PROTO reference laws, convolution, trial paths, BH adjustment. No external crates.

use std::f64::consts::{PI, SQRT_2};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::slice;
use std::sync::atomic::{AtomicI32, Ordering};

// ------------------------------------------------------------------ resource limits and status codes
// Hard limits enforced inside the engine so a public deployment cannot be driven into unbounded CPU or memory use,
// whatever the R layer sends. R reads them through lottery_limits().
const MAX_DRAWS: u64 = 20_000;            // rows analysed per request
const MAX_REPS: u64 = 20_000;             // Monte Carlo repetitions / bootstrap / trials
const MAX_TRIALS: u64 = 2_000;            // PROTO mean-path trials
const MAX_TRIAL_CELLS: u64 = 10_000_000;  // trials x draws doubles (80 MB)
const MAX_WORK: u64 = 400_000_000;        // draws x reps x numbers-per-draw (elementary random picks)
const MAX_VEC: i32 = 1_000_000;           // length of utility-function vectors

// Status codes reported by lottery_last_status(): 0 ok, 1 null pointer, 2 invalid parameters,
// 3 data out of range, 4 request exceeds computation limits, 5 internal error (panic).
static STATUS: AtomicI32 = AtomicI32::new(0);

fn finish(r: std::thread::Result<i32>) {
    STATUS.store(match r { Ok(code) => code, Err(_) => 5 }, Ordering::SeqCst);
}

fn within_budget(draws: u64, reps: u64, per_draw: u64) -> bool {
    draws <= MAX_DRAWS && reps <= MAX_REPS && draws.saturating_mul(reps).saturating_mul(per_draw) <= MAX_WORK
}

#[no_mangle]
pub unsafe extern "C" fn lottery_last_status(out: *mut i32) {
    if !out.is_null() { *out = STATUS.load(Ordering::SeqCst); }
}

/// out = [max_draws, max_reps, max_trials, max_trial_cells, max_work]
#[no_mangle]
pub unsafe extern "C" fn lottery_limits(out: *mut f64) {
    if out.is_null() { return; }
    let o = slice::from_raw_parts_mut(out, 5);
    o[0] = MAX_DRAWS as f64; o[1] = MAX_REPS as f64; o[2] = MAX_TRIALS as f64;
    o[3] = MAX_TRIAL_CELLS as f64; o[4] = MAX_WORK as f64;
}

// ------------------------------------------------------------------ RNG
fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn seed_rng(seed: i32, salt: u64) -> u64 {
    let s = splitmix((seed as i64 as u64) ^ salt);
    if s == 0 { 0x9e3779b97f4a7c15 } else { s }
}

fn next(state: &mut u64) -> u64 {
    *state ^= *state >> 12;
    *state ^= *state << 25;
    *state ^= *state >> 27;
    state.wrapping_mul(2685821657736338717)
}

/// Uniform integer in [0, upper) without modulo bias.
#[inline]
fn next_bounded(state: &mut u64, upper: usize) -> usize {
    if upper <= 1 { return 0; }
    let u = upper as u64;
    let zone = u64::MAX - (u64::MAX % u);
    loop {
        let r = next(state);
        if r < zone { return (r % u) as usize; }
    }
}

/// Partial Fisher-Yates: first k entries of vals become a uniform k-subset.
#[inline]
fn pick(state: &mut u64, vals: &mut [usize], k: usize) {
    let n = vals.len();
    for j in 0..k {
        let t = j + next_bounded(state, n - j);
        vals.swap(j, t);
    }
}

// ------------------------------------------------------------------ special functions
/// Complementary error function, relative error < 1.2e-7 everywhere (accurate in the tails).
fn erfc_nr(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = -z * z - 1.26551223
        + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806
        + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))));
    let r = t * poly.exp();
    if x >= 0.0 { r } else { 2.0 - r }
}

fn normal_cdf(x: f64) -> f64 { 0.5 * erfc_nr(-x / SQRT_2) }

fn two_sided_norm_p(z: f64) -> f64 {
    if !z.is_finite() { return f64::NAN; }
    erfc_nr(z.abs() / SQRT_2).clamp(0.0, 1.0)
}

/// Acklam inverse normal CDF with one Halley refinement step.
fn normal_inv_cdf(p: f64) -> f64 {
    if p <= 0.0 { return f64::NEG_INFINITY; }
    if p >= 1.0 { return f64::INFINITY; }
    const A: [f64; 6] = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
        1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const B: [f64; 5] = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
        6.680131188771972e+01, -1.328068155288572e+01];
    const C: [f64; 6] = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
        -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const D: [f64; 4] = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    const P_LOW: f64 = 0.02425;
    let x = if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= 1.0 - P_LOW {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    let e = normal_cdf(x) - p;
    let u = e * (2.0 * PI).sqrt() * (x * x / 2.0).exp();
    x - u / (1.0 + x * u / 2.0)
}

fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 9] = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if x < 0.5 { return (PI / (PI * x).sin()).ln() - ln_gamma(1.0 - x); }
    let x = x - 1.0;
    let mut a = G[0];
    let t = x + 7.5;
    for (i, g) in G.iter().enumerate().skip(1) { a += g / (x + i as f64); }
    0.5 * (2.0 * PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    const FPMIN: f64 = 1e-300;
    let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN { d = FPMIN; }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=400 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d; if d.abs() < FPMIN { d = FPMIN; }
        c = 1.0 + aa / c; if c.abs() < FPMIN { c = FPMIN; }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d; if d.abs() < FPMIN { d = FPMIN; }
        c = 1.0 + aa / c; if c.abs() < FPMIN { c = FPMIN; }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 3e-14 { break; }
    }
    h
}

/// Regularised incomplete beta I_x(a, b).
fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 { return 0.0; }
    if x >= 1.0 { return 1.0; }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) { bt * betacf(a, b, x) / a } else { 1.0 - bt * betacf(b, a, 1.0 - x) / b }
}

/// Two-sided Student-t p-value.
fn t_two_sided_p(t: f64, df: f64) -> f64 {
    if !t.is_finite() || df <= 0.0 { return f64::NAN; }
    betai(df / 2.0, 0.5, df / (df + t * t)).clamp(0.0, 1.0)
}

fn quantile_sorted(sorted: &[f64], prob: f64) -> f64 {
    let n = sorted.len();
    if n == 0 { return f64::NAN; }
    if n == 1 { return sorted[0]; }
    let idx = prob.clamp(0.0, 1.0) * (n - 1) as f64;
    let (lo, hi) = (idx.floor() as usize, idx.ceil() as usize);
    let f = idx - lo as f64;
    sorted[lo] * (1.0 - f) + sorted[hi] * f
}

// ------------------------------------------------------------------ combinatorics and exact laws
fn choose_f64(n: usize, k: usize) -> f64 {
    if k > n { return 0.0; }
    let mut v = 1.0;
    for j in 0..k { v *= (n - j) as f64 / (j + 1) as f64; }
    v
}

/// C(n-(k-1)(m-1), m) / C(n, m) = P(min gap >= k)
fn choose_ratio(n: usize, m: usize, k: usize) -> f64 {
    let top = n as isize - (k as isize - 1) * (m as isize - 1);
    if top < m as isize { return 0.0; }
    let mut v = 1.0;
    for j in 0..m { v *= (top as usize - j) as f64 / (n - j) as f64; }
    v
}

/// Exact law of the maximum adjacent gap: P(Gmax = k), k = 1..n-1 stored at index k-1.
/// #subsets with all gaps <= k = sum_s c_k(s) (n - s), c_k(s) = compositions of s into m-1 parts in [1,k].
fn max_gap_pmf(n: usize, m: usize) -> Vec<f64> {
    let parts = m - 1;
    let smax = n - 1;
    let total = choose_f64(n, m);
    let mut cdf = vec![0.0f64; n];
    for k in 1..n {
        let mut f = vec![0.0f64; smax + 1];
        f[0] = 1.0;
        for _ in 0..parts {
            let mut pre = vec![0.0f64; smax + 2];
            for s in 0..=smax { pre[s + 1] = pre[s] + f[s]; }
            let mut g = vec![0.0f64; smax + 1];
            for s in 1..=smax {
                let lo = if s > k { s - k } else { 0 };
                g[s] = pre[s] - pre[lo];
            }
            f = g;
        }
        let mut cnt = 0.0;
        for s in 0..=smax { if n > s { cnt += f[s] * (n - s) as f64; } }
        cdf[k] = (cnt / total).min(1.0);
    }
    let mut pmf = vec![0.0f64; n - 1];
    for k in 1..n { pmf[k - 1] = (cdf[k] - cdf[k - 1]).max(0.0); }
    pmf
}

fn pearson_probs(counts: &[f64], probs: &[f64], n_total: f64) -> f64 {
    let mut s = 0.0;
    for (c, p) in counts.iter().zip(probs.iter()) {
        let e = n_total * *p;
        if e > 0.0 { s += (*c - e).powi(2) / e; }
    }
    s
}

fn pearson_flat(counts: &[f64], e: f64) -> f64 {
    counts.iter().map(|v| (v - e).powi(2) / e).sum()
}

// PROTO exact reference laws
const SEQ_PROBS: [f64; 10] = [0.10, 0.18, 0.16, 0.14, 0.12, 0.10, 0.08, 0.06, 0.04, 0.02];
const BINOM7: [f64; 8] = [1.0 / 128.0, 7.0 / 128.0, 21.0 / 128.0, 35.0 / 128.0, 35.0 / 128.0, 21.0 / 128.0, 7.0 / 128.0, 1.0 / 128.0];

fn proto_distinct_probs() -> [f64; 7] {
    let stirling: [f64; 7] = [1.0, 63.0, 301.0, 350.0, 140.0, 21.0, 1.0];
    let mut out = [0.0; 7];
    let mut falling = 1.0;
    for k in 0..7 {
        falling *= (10 - k) as f64;
        out[k] = stirling[k] * falling / 1.0e7;
    }
    out
}

/// Exact laws of the sorted-digit minimum gap (0 = repeat / >0) and maximum gap (capped at 8),
/// obtained by enumerating all 11,440 digit multisets with multinomial weights.
fn proto_exact_gap_laws() -> ([f64; 2], [f64; 9]) {
    fn rec(d: usize, left: usize, c: &mut [usize; 10], mn: &mut [f64; 2], mx: &mut [f64; 9]) {
        if d == 9 {
            c[9] = left;
            let mut w = 5040.0f64;
            for &ci in c.iter() { for t in 2..=ci { w /= t as f64; } }
            w /= 1.0e7;
            let mut sorted = Vec::with_capacity(7);
            for dig in 0..10 { for _ in 0..c[dig] { sorted.push(dig as i32); } }
            let (mut lo, mut hi) = (9, 0);
            for j in 0..6 {
                let g = sorted[j + 1] - sorted[j];
                if g < lo { lo = g; }
                if g > hi { hi = g; }
            }
            mn[if lo == 0 { 0 } else { 1 }] += w;
            mx[(hi as usize).min(8)] += w;
            return;
        }
        for k in 0..=left { c[d] = k; rec(d + 1, left - k, c, mn, mx); }
    }
    let mut mn = [0.0; 2];
    let mut mx = [0.0; 9];
    let mut c = [0usize; 10];
    rec(0, 7, &mut c, &mut mn, &mut mx);
    (mn, mx)
}

fn proto_exact_convolution() -> [f64; 64] {
    let mut dist = vec![0.0f64; 64];
    dist[0] = 1.0;
    let mut len = 1usize;
    for _ in 0..7 {
        let mut nd = vec![0.0f64; 64];
        for i in 0..len {
            let p = dist[i];
            if p == 0.0 { continue; }
            for d in 0..10 { nd[i + d] += p * 0.1; }
        }
        dist = nd;
        len += 9;
    }
    let mut out = [0.0f64; 64];
    out.copy_from_slice(&dist[..64]);
    out
}

// PROTO sum-series statistics
fn proto_shape_stat(sums: &[f64]) -> f64 {
    let n = sums.len();
    if n < 3 { return 0.0; }
    let mean = sums.iter().sum::<f64>() / n as f64;
    let (mut m2, mut m3, mut m4) = (0.0, 0.0, 0.0);
    for &s in sums {
        let d = s - mean;
        let d2 = d * d;
        m2 += d2; m3 += d2 * d; m4 += d2 * d2;
    }
    let v = m2 / n as f64;
    if v <= 0.0 { return 0.0; }
    let sk = (m3 / n as f64) / v.powf(1.5);
    let ku = (m4 / n as f64) / (v * v);
    (n as f64 / 6.0) * (sk * sk + (ku - 3.0).powi(2) / 4.0)
}

fn proto_acf1_stat(sums: &[f64]) -> f64 {
    let n = sums.len();
    if n < 3 { return 0.0; }
    let mean = sums.iter().sum::<f64>() / n as f64;
    let (mut num, mut den) = (0.0, 0.0);
    for i in 0..n {
        let d = sums[i] - mean;
        den += d * d;
        if i + 1 < n { num += d * (sums[i + 1] - mean); }
    }
    if den <= 0.0 { 0.0 } else { num / den }
}

fn rolling_max_abs(sums: &[f64], window: usize, mu: f64, var_s: f64, out: Option<&mut [f64]>) -> f64 {
    let n = sums.len();
    let w = window.max(1).min(n);
    let scale = 1.0 / (var_s * w as f64).sqrt();
    let mut cs = vec![0.0; n + 1];
    for i in 0..n { cs[i + 1] = cs[i] + (sums[i] - mu); }
    let mut best = 0.0f64;
    if let Some(buf) = out {
        for i in 0..n {
            if i + 1 < w { buf[i] = f64::NAN; } else {
                let v = (cs[i + 1] - cs[i + 1 - w]) * scale;
                buf[i] = v;
                best = best.max(v.abs());
            }
        }
    } else {
        for i in (w - 1)..n {
            best = best.max(((cs[i + 1] - cs[i + 1 - w]) * scale).abs());
        }
    }
    best
}

// ------------------------------------------------------------------ small exported utilities
#[no_mangle]
pub unsafe extern "C" fn lottery_bh_adjust(p_values: *const f64, len: *const i32, out_adj: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if p_values.is_null() || len.is_null() || out_adj.is_null() { return 1; }
        let m = *len;
        if m < 1 { return 2; }
        if m > MAX_VEC { return 4; }
        let m = m as usize;
        let p = slice::from_raw_parts(p_values, m);
        let out = slice::from_raw_parts_mut(out_adj, m);
        let mut order: Vec<usize> = (0..m).collect();
        order.sort_by(|&a, &b| p[a].total_cmp(&p[b]));
        let mut running = 1.0f64;
        for i in (0..m).rev() {
            let idx = order[i];
            let v = (p[idx] * m as f64 / (i + 1) as f64).min(running);
            running = v;
            out[idx] = v.clamp(0.0, 1.0);
        }
        0
    })));
}

#[no_mangle]
pub unsafe extern "C" fn lottery_quantiles(values: *const f64, len: *const i32, probs: *const f64, nprobs: *const i32, out: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if values.is_null() || len.is_null() || probs.is_null() || nprobs.is_null() || out.is_null() { return 1; }
        let (n, k) = (*len, *nprobs);
        if n < 1 || k < 1 { return 2; }
        if n > MAX_VEC || k > MAX_VEC { return 4; }
        let mut v: Vec<f64> = slice::from_raw_parts(values, n as usize).iter().cloned().filter(|x| x.is_finite()).collect();
        v.sort_by(|a, b| a.total_cmp(b));
        let pr = slice::from_raw_parts(probs, k as usize);
        let o = slice::from_raw_parts_mut(out, k as usize);
        for i in 0..k as usize { o[i] = quantile_sorted(&v, pr[i]); }
        0
    })));
}

#[no_mangle]
pub unsafe extern "C" fn lottery_proportions(counts: *const f64, len: *const i32, denom: *const f64, out: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if counts.is_null() || len.is_null() || denom.is_null() || out.is_null() { return 1; }
        let n = *len;
        if n < 1 { return 2; }
        if n > MAX_VEC { return 4; }
        let c = slice::from_raw_parts(counts, n as usize);
        let o = slice::from_raw_parts_mut(out, n as usize);
        let d = *denom;
        for i in 0..n as usize { o[i] = if d > 0.0 { c[i] / d } else { f64::NAN }; }
        0
    })));
}

/// Standardised Pearson residual (O - E) / sqrt(E (1 - p0)).
#[no_mangle]
pub unsafe extern "C" fn lottery_std_residuals(counts: *const f64, len: *const i32, expected: *const f64, p0: *const f64, out: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if counts.is_null() || len.is_null() || expected.is_null() || p0.is_null() || out.is_null() { return 1; }
        let n = *len;
        if n < 1 { return 2; }
        if n > MAX_VEC { return 4; }
        let c = slice::from_raw_parts(counts, n as usize);
        let o = slice::from_raw_parts_mut(out, n as usize);
        let (e, p) = (*expected, *p0);
        let sd = (e * (1.0 - p)).sqrt();
        for i in 0..n as usize { o[i] = if sd > 0.0 { (c[i] - e) / sd } else { f64::NAN }; }
        0
    })));
}

/// Binomial proportion band: out = [p0, p0 - 1.96 sd, p0 + 1.96 sd], sd = sqrt(p0 (1-p0) / window).
#[no_mangle]
pub unsafe extern "C" fn lottery_binomial_band(p0: *const f64, window: *const i32, out: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if p0.is_null() || window.is_null() || out.is_null() { return 1; }
        let (p, w) = (*p0, (*window).max(1) as f64);
        let sd = (p * (1.0 - p) / w).sqrt();
        let o = slice::from_raw_parts_mut(out, 3);
        o[0] = p; o[1] = p - 1.96 * sd; o[2] = p + 1.96 * sd;
        0
    })));
}

/// Moments of the sum of m draws from {base,...,base+n-1}; replacement = 1 for i.i.d. digits.
/// out = [mu, var, fpc]
#[no_mangle]
pub unsafe extern "C" fn lottery_sum_moments(n: *const i32, m: *const i32, replacement: *const i32, base: *const f64, out: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if n.is_null() || m.is_null() || replacement.is_null() || base.is_null() || out.is_null() { return 1; }
        let (n, m) = (*n as f64, *m as f64);
        let mu = m * (*base + (n - 1.0) / 2.0);
        let fpc = if *replacement == 1 { 1.0 } else if n > 1.0 { (n - m) / (n - 1.0) } else { 0.0 };
        let var = m * (n * n - 1.0) / 12.0 * fpc;
        let o = slice::from_raw_parts_mut(out, 3);
        o[0] = mu; o[1] = var; o[2] = fpc;
        0
    })));
}

#[no_mangle]
pub unsafe extern "C" fn lottery_min_gap_probs(n: *const i32, m: *const i32, out: *mut f64, len: *const i32) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if n.is_null() || m.is_null() || out.is_null() || len.is_null() { return 1; }
        let (n, m, l) = (*n, *m, *len);
        if n < m || m < 2 || n > 200 || l < 1 { return 2; }
        let (n, m, l) = (n as usize, m as usize, l as usize);
        let p = slice::from_raw_parts_mut(out, l);
        for (i, v) in p.iter_mut().enumerate() {
            *v = (choose_ratio(n, m, i + 1) - choose_ratio(n, m, i + 2)).max(0.0);
        }
        0
    })));
}

#[no_mangle]
pub unsafe extern "C" fn lottery_proto_reference(out_distinct: *mut f64, out_steps: *mut f64) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if out_distinct.is_null() || out_steps.is_null() { return 1; }
        slice::from_raw_parts_mut(out_distinct, 7).copy_from_slice(&proto_distinct_probs());
        slice::from_raw_parts_mut(out_steps, 10).copy_from_slice(&SEQ_PROBS);
        0
    })));
}

// ------------------------------------------------------------------ CLT / Student-t / bootstrap
/// Mean-of-sums diagnostics for any game.
/// out_scalars = [obs_mean, obs_sd, z_clt, p_clt, t, p_t, p_boot_centered, excess_kurtosis, N]
#[no_mangle]
pub unsafe extern "C" fn lottery_clt_summary(
    sums: *const f64, draws: *const i32, mu: *const f64, var_s: *const f64, reps: *const i32, seed: *const i32,
    out_z_path: *mut f64, out_scalars: *mut f64,
) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        if [sums as usize, draws as usize, mu as usize, var_s as usize, reps as usize, seed as usize, out_z_path as usize, out_scalars as usize].contains(&0) { return 1; }
        let nd = *draws;
        if nd < 1 { return 2; }
        let nd = nd as usize;
        let (mu, var_s) = (*mu, *var_s);
        let b = (*reps).clamp(1, 5000) as usize;
        if !within_budget(nd as u64, b as u64, 1) { return 4; }
        let x = slice::from_raw_parts(sums, nd);
        let nf = nd as f64;
        let obs_mean = x.iter().sum::<f64>() / nf;
        let obs_sd = if nd > 1 { (x.iter().map(|s| (s - obs_mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt() } else { f64::NAN };
        let z = (obs_mean - mu) / (var_s / nf).sqrt();
        let p_clt = two_sided_norm_p(z);
        let t = if nd > 1 && obs_sd.is_finite() && obs_sd > 0.0 { (obs_mean - mu) / (obs_sd / nf.sqrt()) } else { f64::NAN };
        let p_t = if t.is_finite() { t_two_sided_p(t, nf - 1.0) } else { f64::NAN };

        let mut state = seed_rng(*seed, 0x2545f4914f6cdd1d);
        let mut sim = Vec::with_capacity(b);
        for _ in 0..b {
            let mut s = 0.0;
            for _ in 0..nd { s += x[next_bounded(&mut state, nd)]; }
            sim.push(s / nf);
        }
        let sim_mean = sim.iter().sum::<f64>() / b as f64;
        let dev = (obs_mean - mu).abs();
        let ex = sim.iter().filter(|v| (**v - sim_mean).abs() >= dev - 1e-12).count();
        let p_boot = (ex + 1) as f64 / (b + 1) as f64;

        let kurt = if nd > 3 && obs_sd.is_finite() && obs_sd > 0.0 {
            let v = x.iter().map(|s| (s - obs_mean).powi(2)).sum::<f64>() / nf;
            x.iter().map(|s| (s - obs_mean).powi(4)).sum::<f64>() / nf / (v * v) - 3.0
        } else { f64::NAN };

        let zp = slice::from_raw_parts_mut(out_z_path, nd);
        let mut cs = 0.0;
        for i in 0..nd {
            cs += x[i];
            let n_f = (i + 1) as f64;
            zp[i] = (cs / n_f - mu) / (var_s / n_f).sqrt();
        }
        let o = slice::from_raw_parts_mut(out_scalars, 9);
        o[0] = obs_mean; o[1] = obs_sd; o[2] = z; o[3] = p_clt; o[4] = t; o[5] = p_t;
        o[6] = p_boot; o[7] = kurt; o[8] = nf;
        0
    })));
}

// ------------------------------------------------------------------ pool games (TZOKER, Eurojackpot, LOTTO, custom)
/// One-call analysis for pool/pick games: observed descriptives, exact reference laws and Monte Carlo p-values.
/// out_p = [main_uniformity, min_gap, max_gap, mean_max_gap, rolling_scan, bonus_uniformity, bonus_gap]  (NaN if n/a)
/// out_scalars = [consecutive_rate, bonus_expected, bonus_mean_gap, obs_mean_max, null_mean_max, null_sd_mean_max, main_chisq, bonus_chisq]
#[no_mangle]
pub unsafe extern "C" fn lottery_pool_analyze(
    data: *const i32, bonus: *const i32, pool: *const i32, picked: *const i32, bpool: *const i32, bpicked: *const i32,
    draws: *const i32, reps: *const i32, seed: *const i32, window: *const i32,
    out_p: *mut f64, out_main_counts: *mut f64, out_min_counts: *mut f64, out_max_counts: *mut f64,
    out_min_exp: *mut f64, out_max_exp: *mut f64, out_bonus_counts: *mut f64, out_bgap_counts: *mut f64,
    out_bgap_exp: *mut f64, out_rolling: *mut f64, out_scalars: *mut f64,
) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        let ptrs = [data as usize, bonus as usize, pool as usize, picked as usize, bpool as usize, bpicked as usize,
            draws as usize, reps as usize, seed as usize, window as usize, out_p as usize, out_main_counts as usize,
            out_min_counts as usize, out_max_counts as usize, out_min_exp as usize, out_max_exp as usize,
            out_bonus_counts as usize, out_bgap_counts as usize, out_bgap_exp as usize, out_rolling as usize, out_scalars as usize];
        if ptrs.contains(&0) { return 1; }
        let (n, m, bn, bm, nd, b, w) = (*pool, *picked, *bpool, *bpicked, *draws, *reps, *window);
        if n < 2 || m < 2 || m > n || n > 200 || nd < 1 || b < 1 || w < 1 || w > nd || bm < 0 || bm > bn.max(0) || bn > 200 { return 2; }
        if bm == 2 && bn < 2 { return 2; }
        let (n, m, bn, bm, nd, b, w) = (n as usize, m as usize, bn as usize, bm as usize, nd as usize, b as usize, w as usize);
        if !within_budget(nd as u64, b as u64, (m + bm) as u64) { return 4; }
        let x = slice::from_raw_parts(data, nd * m);
        if x.iter().any(|&v| v < 1 || v > n as i32) { return 3; }
        let bx: &[i32] = if bm > 0 { slice::from_raw_parts(bonus, nd * bm) } else { &[] };
        if bm > 0 && bx.iter().any(|&v| v < 1 || v > bn as i32) { return 3; }
        let ndf = nd as f64;

        // exact reference laws
        let gl = n - 1;
        let mut min_p = vec![0.0f64; gl];
        for k in 1..n { min_p[k - 1] = (choose_ratio(n, m, k) - choose_ratio(n, m, k + 1)).max(0.0); }
        let max_p = max_gap_pmf(n, m);
        let mu_max: f64 = max_p.iter().enumerate().map(|(i, p)| (i + 1) as f64 * p).sum();
        let var_max: f64 = max_p.iter().enumerate().map(|(i, p)| ((i + 1) as f64 - mu_max).powi(2) * p).sum();
        let p_con = 1.0 - choose_ratio(n, m, 2);
        let bgap_p: Vec<f64> = if bm == 2 {
            let c2 = (bn * (bn - 1)) as f64 / 2.0;
            (1..bn).map(|g| (bn - g) as f64 / c2).collect()
        } else { Vec::new() };

        // observed statistics
        let mut obs_min = vec![0.0f64; gl];
        let mut obs_max = vec![0.0f64; gl];
        let mut main_counts = vec![0.0f64; n];
        let mut obs_con = vec![0.0f64; nd];
        let mut obs_sum_max = 0.0;
        let mut row = vec![0i32; m];
        for i in 0..nd {
            row.copy_from_slice(&x[i * m..(i + 1) * m]);
            for &v in row.iter() { main_counts[v as usize - 1] += 1.0; }
            row.sort_unstable();
            let (mut lo, mut hi) = (n, 0usize);
            for a in row.windows(2) {
                let g = (a[1] - a[0]) as usize;
                if g < lo { lo = g; }
                if g > hi { hi = g; }
            }
            obs_min[lo - 1] += 1.0;
            obs_max[hi - 1] += 1.0;
            obs_sum_max += hi as f64;
            if lo == 1 { obs_con[i] = 1.0; }
        }
        let mut bonus_counts = vec![0.0f64; bn.max(1)];
        let mut bgap_counts = vec![0.0f64; bn.max(2) - 1];
        if bm > 0 {
            for i in 0..nd {
                for j in 0..bm { bonus_counts[bx[i * bm + j] as usize - 1] += 1.0; }
                if bm == 2 {
                    let g = (bx[i * 2] - bx[i * 2 + 1]).unsigned_abs() as usize;
                    if g >= 1 && g < bn { bgap_counts[g - 1] += 1.0; }
                }
            }
        }
        let e_main = ndf * m as f64 / n as f64;
        let e_bonus = if bm > 0 { ndf * bm as f64 / bn as f64 } else { 1.0 };
        let stat_main = pearson_flat(&main_counts, e_main);
        let stat_min = pearson_probs(&obs_min, &min_p, ndf);
        let stat_max = pearson_probs(&obs_max, &max_p, ndf);
        let dev_mean = (obs_sum_max / ndf - mu_max).abs();
        let stat_bonus = if bm > 0 { pearson_flat(&bonus_counts, e_bonus) } else { 0.0 };
        let stat_bgap = if bm == 2 { pearson_probs(&bgap_counts, &bgap_p, ndf) } else { 0.0 };

        let roll_dev = |v: &[f64]| -> f64 {
            let mut sum: f64 = v[..w].iter().sum();
            let mut best = (sum / w as f64 - p_con).abs();
            for i in w..v.len() {
                sum += v[i] - v[i - w];
                best = best.max((sum / w as f64 - p_con).abs());
            }
            best
        };
        let stat_roll = roll_dev(&obs_con);

        // Monte Carlo under the fair model
        let mut state = seed_rng(*seed, 0x94d049bb133111eb);
        let mut vals: Vec<usize> = (1..=n).collect();
        let mut bvals: Vec<usize> = (1..=bn.max(1)).collect();
        let mut chosen = vec![0usize; m];
        let (mut e_main_c, mut e_min, mut e_max, mut e_mean, mut e_roll, mut e_bon, mut e_bgap) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
        for _ in 0..b {
            let mut cmain = vec![0.0f64; n];
            let mut cm = vec![0.0f64; gl];
            let mut cx = vec![0.0f64; gl];
            let mut con = vec![0.0f64; nd];
            let mut cb = vec![0.0f64; bn.max(1)];
            let mut cbg = vec![0.0f64; bn.max(2) - 1];
            let mut sum_max = 0.0;
            for i in 0..nd {
                pick(&mut state, &mut vals, m);
                chosen.copy_from_slice(&vals[..m]);
                for &v in chosen.iter() { cmain[v - 1] += 1.0; }
                chosen.sort_unstable();
                let (mut lo, mut hi) = (n, 0usize);
                for a in chosen.windows(2) {
                    let g = a[1] - a[0];
                    if g < lo { lo = g; }
                    if g > hi { hi = g; }
                }
                cm[lo - 1] += 1.0;
                cx[hi - 1] += 1.0;
                sum_max += hi as f64;
                if lo == 1 { con[i] = 1.0; }
                if bm > 0 {
                    pick(&mut state, &mut bvals, bm);
                    for j in 0..bm { cb[bvals[j] - 1] += 1.0; }
                    if bm == 2 {
                        let g = if bvals[0] > bvals[1] { bvals[0] - bvals[1] } else { bvals[1] - bvals[0] };
                        cbg[g - 1] += 1.0;
                    }
                }
            }
            if pearson_flat(&cmain, e_main) >= stat_main - 1e-9 { e_main_c += 1; }
            if pearson_probs(&cm, &min_p, ndf) >= stat_min - 1e-9 { e_min += 1; }
            if pearson_probs(&cx, &max_p, ndf) >= stat_max - 1e-9 { e_max += 1; }
            if (sum_max / ndf - mu_max).abs() >= dev_mean - 1e-12 { e_mean += 1; }
            if roll_dev(&con) >= stat_roll - 1e-12 { e_roll += 1; }
            if bm > 0 && pearson_flat(&cb, e_bonus) >= stat_bonus - 1e-9 { e_bon += 1; }
            if bm == 2 && pearson_probs(&cbg, &bgap_p, ndf) >= stat_bgap - 1e-9 { e_bgap += 1; }
        }
        let den = (b + 1) as f64;
        let pv = |e: usize| (e + 1) as f64 / den;

        let op = slice::from_raw_parts_mut(out_p, 7);
        op[0] = pv(e_main_c); op[1] = pv(e_min); op[2] = pv(e_max); op[3] = pv(e_mean); op[4] = pv(e_roll);
        op[5] = if bm > 0 { pv(e_bon) } else { f64::NAN };
        op[6] = if bm == 2 { pv(e_bgap) } else { f64::NAN };

        slice::from_raw_parts_mut(out_main_counts, n).copy_from_slice(&main_counts);
        slice::from_raw_parts_mut(out_min_counts, gl).copy_from_slice(&obs_min);
        slice::from_raw_parts_mut(out_max_counts, gl).copy_from_slice(&obs_max);
        slice::from_raw_parts_mut(out_min_exp, gl).copy_from_slice(&min_p);
        slice::from_raw_parts_mut(out_max_exp, gl).copy_from_slice(&max_p);
        if bm > 0 {
            slice::from_raw_parts_mut(out_bonus_counts, bn).copy_from_slice(&bonus_counts[..bn]);
        }
        if bm == 2 {
            slice::from_raw_parts_mut(out_bgap_counts, bn - 1).copy_from_slice(&bgap_counts);
            slice::from_raw_parts_mut(out_bgap_exp, bn - 1).copy_from_slice(&bgap_p);
        }
        let roll = slice::from_raw_parts_mut(out_rolling, nd);
        let mut sum: f64 = 0.0;
        for i in 0..nd {
            sum += obs_con[i];
            if i >= w { sum -= obs_con[i - w]; }
            roll[i] = if i + 1 < w { f64::NAN } else { sum / w as f64 };
        }
        let sc = slice::from_raw_parts_mut(out_scalars, 8);
        sc[0] = obs_min[0] / ndf;
        sc[1] = if bm > 0 { e_bonus } else { f64::NAN };
        sc[2] = if bm == 2 { bgap_counts.iter().enumerate().map(|(i, c)| (i + 1) as f64 * c).sum::<f64>() / ndf } else { f64::NAN };
        sc[3] = obs_sum_max / ndf;
        sc[4] = mu_max;
        sc[5] = (var_max / ndf).sqrt();
        sc[6] = stat_main;
        sc[7] = if bm > 0 { stat_bonus } else { f64::NAN };
        0
    })));
}

// ------------------------------------------------------------------ PROTO
/// Path-wise and distributional diagnostics for the 7-digit sum.
#[no_mangle]
pub unsafe extern "C" fn lottery_proto_full(
    data: *const i32, draws: *const i32, reps: *const i32, seed: *const i32, window: *const i32,
    out_sums: *mut f64, out_digit_counts: *mut i32, out_rolling: *mut f64, out_obs_path: *mut f64,
    out_clt_lo: *mut f64, out_clt_hi: *mut f64, out_exact_pmf: *mut f64, out_norm_quantiles: *mut f64, out_scalars: *mut f64,
) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        let ptrs = [data as usize, draws as usize, reps as usize, seed as usize, window as usize, out_sums as usize,
            out_digit_counts as usize, out_rolling as usize, out_obs_path as usize, out_clt_lo as usize,
            out_clt_hi as usize, out_exact_pmf as usize, out_norm_quantiles as usize, out_scalars as usize];
        if ptrs.contains(&0) { return 1; }
        let (nd, b, w) = (*draws, *reps, *window);
        if nd < 1 || b < 1 { return 2; }
        let (nd, b, w) = (nd as usize, b as usize, w.max(1) as usize);
        if !within_budget(nd as u64, b as u64, 7) { return 4; }
        let x = slice::from_raw_parts(data, nd * 7);
        if x.iter().any(|&d| d < 0 || d > 9) { return 3; }
        let (mu, var_s) = (31.5f64, 57.75f64);
        let sd_s = var_s.sqrt();

        let sums = slice::from_raw_parts_mut(out_sums, nd);
        let counts = slice::from_raw_parts_mut(out_digit_counts, 10);
        counts.fill(0);
        let mut pos_sum = [0.0f64; 7];
        for i in 0..nd {
            let mut s = 0.0;
            for j in 0..7 {
                let d = x[i * 7 + j] as usize;
                s += d as f64;
                counts[d] += 1;
                pos_sum[j] += d as f64;
            }
            sums[i] = s;
        }
        let nf = nd as f64;
        let obs_mean = sums.iter().sum::<f64>() / nf;
        let obs_var_pop = sums.iter().map(|s| (s - obs_mean).powi(2)).sum::<f64>() / nf;
        let obs_sd = if nd > 1 { (sums.iter().map(|s| (s - obs_mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt() } else { 0.0 };
        let z_mean = (obs_mean - mu) / (var_s / nf).sqrt();
        let clt_p = two_sided_norm_p(z_mean);

        let roll_buf = slice::from_raw_parts_mut(out_rolling, nd);
        let obs_roll = rolling_max_abs(sums, w, mu, var_s, Some(roll_buf));
        let obs_shape = proto_shape_stat(sums);
        let obs_acf = proto_acf1_stat(sums).abs();
        let pos_z = |ps: &[f64; 7]| ps.iter().map(|s| ((s / nf - 4.5) / (8.25 / nf).sqrt()).abs()).fold(0.0f64, f64::max);
        let obs_pos = pos_z(&pos_sum);

        let path = slice::from_raw_parts_mut(out_obs_path, nd);
        let (mut cs, mut obs_sup) = (0.0, 0.0f64);
        for i in 0..nd {
            cs += sums[i];
            let n_f = (i + 1) as f64;
            path[i] = (cs / n_f - mu) / (var_s / n_f).sqrt();
            obs_sup = obs_sup.max(path[i].abs());
        }

        let mut w_mean = vec![0.0f64; nd];
        let mut w_m2 = vec![0.0f64; nd];
        let mut sim_sup_all = Vec::with_capacity(b);
        let mut exceed = [0usize; 6];
        let mut state = seed_rng(*seed, 0x123456789abcdef0);
        let mut sim = vec![0.0f64; nd];
        for r in 0..b {
            let mut pos = [0.0f64; 7];
            let (mut cs2, mut sup) = (0.0, 0.0f64);
            for i in 0..nd {
                let mut s = 0.0;
                for j in 0..7 {
                    let d = next_bounded(&mut state, 10) as f64;
                    s += d;
                    pos[j] += d;
                }
                sim[i] = s;
                cs2 += s;
                let n_f = (i + 1) as f64;
                let z = (cs2 / n_f - mu) / (var_s / n_f).sqrt();
                sup = sup.max(z.abs());
                let delta = z - w_mean[i];
                w_mean[i] += delta / (r + 1) as f64;
                w_m2[i] += delta * (z - w_mean[i]);
            }
            sim_sup_all.push(sup);
            let sm = sim.iter().sum::<f64>() / nf;
            let sv = sim.iter().map(|s| (s - sm).powi(2)).sum::<f64>() / nf;
            let ov = [(obs_mean - mu).abs(), (obs_var_pop - var_s).abs(), obs_shape, obs_acf, obs_roll, obs_pos];
            let sv_vec = [(sm - mu).abs(), (sv - var_s).abs(), proto_shape_stat(&sim), proto_acf1_stat(&sim).abs(),
                rolling_max_abs(&sim, w, mu, var_s, None), pos_z(&pos)];
            for k in 0..6 { if sv_vec[k] >= ov[k] - 1e-12 { exceed[k] += 1; } }
        }
        let lo = slice::from_raw_parts_mut(out_clt_lo, nd);
        let hi = slice::from_raw_parts_mut(out_clt_hi, nd);
        for i in 0..nd {
            let s = if b > 1 { (w_m2[i] / (b - 1) as f64).sqrt() } else { 0.0 };
            lo[i] = w_mean[i] - 1.96 * s;
            hi[i] = w_mean[i] + 1.96 * s;
        }
        let ex_sup = sim_sup_all.iter().filter(|&&v| v >= obs_sup - 1e-12).count();
        sim_sup_all.sort_by(|a, b| a.total_cmp(b));
        let c95 = quantile_sorted(&sim_sup_all, 0.95);
        slice::from_raw_parts_mut(out_exact_pmf, 64).copy_from_slice(&proto_exact_convolution());
        let probs = [0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99];
        let q = slice::from_raw_parts_mut(out_norm_quantiles, 9);
        for (i, &p) in probs.iter().enumerate() { q[i] = mu + sd_s * normal_inv_cdf(p); }
        let den = (b + 1) as f64;
        let sc = slice::from_raw_parts_mut(out_scalars, 13);
        sc[0] = obs_mean; sc[1] = obs_sd; sc[2] = z_mean; sc[3] = clt_p;
        for k in 0..6 { sc[4 + k] = (exceed[k] + 1) as f64 / den; }
        sc[10] = obs_sup; sc[11] = c95; sc[12] = (ex_sup + 1) as f64 / den;
        0
    })));
}

/// Position, pattern, gap, distinct-digit and parity tests for PROTO (exact reference laws).
#[no_mangle]
pub unsafe extern "C" fn lottery_proto_tests(
    data: *const i32, draws: *const i32, reps: *const i32, seed: *const i32,
    out_stats: *mut f64, out_pos_counts: *mut i32, out_pos_chisq: *mut f64, out_adj_cors: *mut f64,
    out_exp_min: *mut f64, out_obs_min: *mut i32, out_exp_max: *mut f64, out_obs_max: *mut i32,
    out_seq_counts: *mut i32, out_obs_distinct: *mut i32, out_obs_even: *mut i32, out_obs_high: *mut i32,
) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        let ptrs = [data as usize, draws as usize, reps as usize, seed as usize, out_stats as usize, out_pos_counts as usize,
            out_pos_chisq as usize, out_adj_cors as usize, out_exp_min as usize, out_obs_min as usize, out_exp_max as usize,
            out_obs_max as usize, out_seq_counts as usize, out_obs_distinct as usize, out_obs_even as usize, out_obs_high as usize];
        if ptrs.contains(&0) { return 1; }
        let (nd, b) = (*draws, *reps);
        if nd < 1 || b < 1 { return 2; }
        let (nd, b) = (nd as usize, b as usize);
        if !within_budget(nd as u64, b as u64, 7) { return 4; }
        let x = slice::from_raw_parts(data, nd * 7);
        if x.iter().any(|&d| d < 0 || d > 9) { return 3; }
        let ndf = nd as f64;

        let (exp_min, exp_max) = proto_exact_gap_laws();
        let distinct_p = proto_distinct_probs();

        let mut pos_counts = [0i32; 70];
        let (mut obs_min, mut obs_max) = ([0i32; 2], [0i32; 9]);
        let (mut seq_counts, mut obs_distinct) = ([0i32; 10], [0i32; 7]);
        let (mut obs_even, mut obs_high) = ([0i32; 8], [0i32; 8]);
        let mut sums = vec![0.0f64; nd];
        for i in 0..nd {
            let row = &x[i * 7..(i + 1) * 7];
            let mut sorted = [0i32; 7];
            let mut seen = [false; 10];
            let (mut ev, mut hg, mut s) = (0usize, 0usize, 0i32);
            for j in 0..7 {
                let d = row[j];
                sorted[j] = d;
                seen[d as usize] = true;
                pos_counts[j * 10 + d as usize] += 1;
                if d % 2 == 0 { ev += 1; }
                if d >= 5 { hg += 1; }
                s += d;
                if j > 0 { seq_counts[(d - row[j - 1]).abs() as usize] += 1; }
            }
            sorted.sort_unstable();
            let (mut lo, mut hi) = (9i32, 0i32);
            for j in 0..6 {
                let g = sorted[j + 1] - sorted[j];
                if g < lo { lo = g; }
                if g > hi { hi = g; }
            }
            obs_min[if lo == 0 { 0 } else { 1 }] += 1;
            obs_max[(hi as usize).min(8)] += 1;
            obs_distinct[seen.iter().filter(|&&v| v).count() - 1] += 1;
            obs_even[ev] += 1;
            obs_high[hg] += 1;
            sums[i] = s as f64;
        }
        let e_pos = ndf / 10.0;
        let pc = slice::from_raw_parts_mut(out_pos_chisq, 7);
        for j in 0..7 {
            pc[j] = (0..10).map(|d| (pos_counts[j * 10 + d] as f64 - e_pos).powi(2) / e_pos).sum();
        }
        let ac = slice::from_raw_parts_mut(out_adj_cors, 6);
        for j in 0..6 {
            let (mut mx, mut my) = (0.0, 0.0);
            for i in 0..nd { mx += x[i * 7 + j] as f64; my += x[i * 7 + j + 1] as f64; }
            mx /= ndf; my /= ndf;
            let (mut cov, mut vx, mut vy) = (0.0, 0.0, 0.0);
            for i in 0..nd {
                let dx = x[i * 7 + j] as f64 - mx;
                let dy = x[i * 7 + j + 1] as f64 - my;
                cov += dx * dy; vx += dx * dx; vy += dy * dy;
            }
            ac[j] = if vx > 0.0 && vy > 0.0 { cov / (vx * vy).sqrt() } else { 0.0 };
        }
        let acf1 = proto_acf1_stat(&sums);
        let acf_p = if nd > 2 { two_sided_norm_p(acf1 * ndf.sqrt()) } else { 1.0 };

        let f = |v: &[i32]| -> Vec<f64> { v.iter().map(|&c| c as f64).collect() };
        let stat_min = pearson_probs(&f(&obs_min), &exp_min, ndf);
        let stat_max = pearson_probs(&f(&obs_max), &exp_max, ndf);
        let stat_seq = pearson_probs(&f(&seq_counts), &SEQ_PROBS, 6.0 * ndf);
        let stat_dist = pearson_probs(&f(&obs_distinct), &distinct_p, ndf);
        let stat_even = pearson_probs(&f(&obs_even), &BINOM7, ndf);
        let stat_high = pearson_probs(&f(&obs_high), &BINOM7, ndf);

        let mut state = seed_rng(*seed, 0xa24baed4963ee407);
        let mut ex = [0usize; 6];
        for _ in 0..b {
            let (mut cm, mut cx, mut csq) = ([0.0f64; 2], [0.0f64; 9], [0.0f64; 10]);
            let (mut cd, mut ce, mut ch) = ([0.0f64; 7], [0.0f64; 8], [0.0f64; 8]);
            for _ in 0..nd {
                let mut row = [0i32; 7];
                let mut seen = [false; 10];
                let (mut ev, mut hg) = (0usize, 0usize);
                for j in 0..7 {
                    let d = next_bounded(&mut state, 10) as i32;
                    row[j] = d;
                    seen[d as usize] = true;
                    if d % 2 == 0 { ev += 1; }
                    if d >= 5 { hg += 1; }
                    if j > 0 { csq[(d - row[j - 1]).abs() as usize] += 1.0; }
                }
                row.sort_unstable();
                let (mut lo, mut hi) = (9i32, 0i32);
                for j in 0..6 {
                    let g = row[j + 1] - row[j];
                    if g < lo { lo = g; }
                    if g > hi { hi = g; }
                }
                cm[if lo == 0 { 0 } else { 1 }] += 1.0;
                cx[(hi as usize).min(8)] += 1.0;
                cd[seen.iter().filter(|&&v| v).count() - 1] += 1.0;
                ce[ev] += 1.0;
                ch[hg] += 1.0;
            }
            if pearson_probs(&cm, &exp_min, ndf) >= stat_min - 1e-9 { ex[0] += 1; }
            if pearson_probs(&cx, &exp_max, ndf) >= stat_max - 1e-9 { ex[1] += 1; }
            if pearson_probs(&csq, &SEQ_PROBS, 6.0 * ndf) >= stat_seq - 1e-9 { ex[2] += 1; }
            if pearson_probs(&cd, &distinct_p, ndf) >= stat_dist - 1e-9 { ex[3] += 1; }
            if pearson_probs(&ce, &BINOM7, ndf) >= stat_even - 1e-9 { ex[4] += 1; }
            if pearson_probs(&ch, &BINOM7, ndf) >= stat_high - 1e-9 { ex[5] += 1; }
        }
        let den = (b + 1) as f64;
        let os = slice::from_raw_parts_mut(out_stats, 12);
        os[0] = (ex[0] + 1) as f64 / den;
        os[1] = (ex[1] + 1) as f64 / den;
        os[2] = stat_seq;
        os[3] = (ex[2] + 1) as f64 / den;
        os[4] = acf1;
        os[5] = acf_p;
        os[6] = stat_dist;
        os[7] = (ex[3] + 1) as f64 / den;
        os[8] = (ex[4] + 1) as f64 / den;
        os[9] = (ex[5] + 1) as f64 / den;
        os[10] = obs_min[0] as f64 / ndf;
        os[11] = exp_min[0];
        slice::from_raw_parts_mut(out_pos_counts, 70).copy_from_slice(&pos_counts);
        slice::from_raw_parts_mut(out_exp_min, 2).copy_from_slice(&exp_min);
        slice::from_raw_parts_mut(out_obs_min, 2).copy_from_slice(&obs_min);
        slice::from_raw_parts_mut(out_exp_max, 9).copy_from_slice(&exp_max);
        slice::from_raw_parts_mut(out_obs_max, 9).copy_from_slice(&obs_max);
        slice::from_raw_parts_mut(out_seq_counts, 10).copy_from_slice(&seq_counts);
        slice::from_raw_parts_mut(out_obs_distinct, 7).copy_from_slice(&obs_distinct);
        slice::from_raw_parts_mut(out_obs_even, 8).copy_from_slice(&obs_even);
        slice::from_raw_parts_mut(out_obs_high, 8).copy_from_slice(&obs_high);
        0
    })));
}

/// Trial-aggregated Monte Carlo mean path vs the observed Z(n) path.
/// out_scalars = [D_L2, D_sup, p_L2, p_sup]
#[no_mangle]
pub unsafe extern "C" fn lottery_proto_trial_means(
    obs_path: *const f64, draws: *const i32, trials: *const i32, seed: *const i32,
    out_mc_mean_path: *mut f64, out_mc_sd_path: *mut f64, out_diff_path: *mut f64, out_scalars: *mut f64,
) {
    finish(catch_unwind(AssertUnwindSafe(|| -> i32 {
        let ptrs = [obs_path as usize, draws as usize, trials as usize, seed as usize, out_mc_mean_path as usize,
            out_mc_sd_path as usize, out_diff_path as usize, out_scalars as usize];
        if ptrs.contains(&0) { return 1; }
        let (nd, t) = (*draws, *trials);
        if nd < 1 || t < 2 { return 2; }
        let (nd, t) = (nd as usize, t as usize);
        if t as u64 > MAX_TRIALS || (t as u64) * (nd as u64) > MAX_TRIAL_CELLS || !within_budget(nd as u64, t as u64, 7) { return 4; }
        let obs = slice::from_raw_parts(obs_path, nd);
        if obs.iter().any(|v| !v.is_finite()) { return 3; }
        let (mu, var_s) = (31.5f64, 57.75f64);
        let mut paths = vec![0.0f64; t * nd];
        let mut mean = vec![0.0f64; nd];
        let mut state = seed_rng(*seed, 0x4f1b2c3d5e6f7a8b);
        for k in 0..t {
            let mut cs = 0.0;
            for i in 0..nd {
                let mut s = 0.0;
                for _ in 0..7 { s += next_bounded(&mut state, 10) as f64; }
                cs += s;
                let n_f = (i + 1) as f64;
                let z = (cs / n_f - mu) / (var_s / n_f).sqrt();
                paths[k * nd + i] = z;
                mean[i] += z;
            }
        }
        for v in mean.iter_mut() { *v /= t as f64; }
        let sd = slice::from_raw_parts_mut(out_mc_sd_path, nd);
        let mb = slice::from_raw_parts_mut(out_mc_mean_path, nd);
        let db = slice::from_raw_parts_mut(out_diff_path, nd);
        mb.copy_from_slice(&mean);
        let (mut o_l2, mut o_sup) = (0.0, 0.0f64);
        for i in 0..nd {
            let mut m2 = 0.0;
            for k in 0..t { m2 += (paths[k * nd + i] - mean[i]).powi(2); }
            sd[i] = (m2 / (t - 1) as f64).sqrt();
            let d = obs[i] - mean[i];
            db[i] = d;
            o_l2 += d * d;
            o_sup = o_sup.max(d.abs());
        }
        o_l2 /= nd as f64;
        let (mut e_l2, mut e_sup) = (0usize, 0usize);
        let loo = (t - 1) as f64;
        for k in 0..t {
            let (mut l2, mut sup) = (0.0, 0.0f64);
            for i in 0..nd {
                let lm = (mean[i] * t as f64 - paths[k * nd + i]) / loo;
                let d = paths[k * nd + i] - lm;
                l2 += d * d;
                sup = sup.max(d.abs());
            }
            l2 /= nd as f64;
            if l2 >= o_l2 - 1e-12 { e_l2 += 1; }
            if sup >= o_sup - 1e-12 { e_sup += 1; }
        }
        let sc = slice::from_raw_parts_mut(out_scalars, 4);
        sc[0] = o_l2; sc[1] = o_sup;
        sc[2] = (e_l2 + 1) as f64 / (t + 1) as f64;
        sc[3] = (e_sup + 1) as f64 / (t + 1) as f64;
        0
    })));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64) -> bool { (a - b).abs() <= tol }

    #[test]
    fn bh_matches_known_values() {
        let p = [0.001, 0.02, 0.2, 0.5, 0.9];
        let mut out = [0.0; 5];
        let len = 5i32;
        unsafe { lottery_bh_adjust(p.as_ptr(), &len, out.as_mut_ptr()); }
        let want = [0.005, 0.05, 1.0 / 3.0, 0.625, 0.9];
        for i in 0..5 { assert!(close(out[i], want[i], 1e-12)); }
    }

    #[test]
    fn student_t_and_normal_tails() {
        assert!(close(t_two_sided_p(2.0, 10.0), 0.0733880, 1e-5));
        assert!(close(two_sided_norm_p(1.96), 0.0499958, 1e-6));
        assert!(close(normal_inv_cdf(0.975), 1.959964, 1e-5));
    }

    #[test]
    fn gap_laws_sum_to_one() {
        let s: f64 = max_gap_pmf(49, 6).iter().sum();
        assert!(close(s, 1.0, 1e-9));
        let mn: f64 = (1..49).map(|k| choose_ratio(49, 6, k) - choose_ratio(49, 6, k + 1)).sum();
        assert!(close(mn, 1.0, 1e-9));
        assert!(close(choose_ratio(49, 6, 2), 0.5048015505924849, 1e-9));
    }

    #[test]
    fn max_gap_matches_bruteforce() {
        let (n, m) = (9usize, 4usize);
        let pmf = max_gap_pmf(n, m);
        let mut counts = vec![0.0f64; n - 1];
        let mut total = 0.0;
        for mask in 0u32..(1 << n) {
            if mask.count_ones() as usize != m { continue; }
            let v: Vec<usize> = (0..n).filter(|i| mask >> i & 1 == 1).collect();
            let g = v.windows(2).map(|a| a[1] - a[0]).max().unwrap();
            counts[g - 1] += 1.0; total += 1.0;
        }
        for k in 0..n - 1 { assert!(close(pmf[k], counts[k] / total, 1e-12)); }
    }

    #[test]
    fn proto_laws_are_exact() {
        assert!(close(proto_distinct_probs().iter().sum::<f64>(), 1.0, 1e-12));
        let (mn, mx) = proto_exact_gap_laws();
        assert!(close(mn.iter().sum::<f64>(), 1.0, 1e-12));
        assert!(close(mx.iter().sum::<f64>(), 1.0, 1e-12));
        assert!(close(mn[1], 604800.0 / 1.0e7, 1e-12));
        let conv = proto_exact_convolution();
        assert!(close(conv.iter().sum::<f64>(), 1.0, 1e-12));
        assert!(close(conv[31], conv[32], 1e-12));
    }

    #[test]
    fn limits_are_enforced() {
        assert!(!within_budget(MAX_DRAWS + 1, 1, 1));
        assert!(!within_budget(20_000, 2_100, 7));
        assert!(within_budget(5_000, 2_000, 7));
    }
}
