//! PARETO Rust -> WebAssembly High-Speed Statistical & Monte Carlo Kernel
//! Compiled via: rustc --target wasm32-unknown-unknown -C opt-level=3 -C lto=fat -C codegen-units=1 -C strip=symbols --crate-type=cdylib wasm-kernel/src/lib.rs -o public/pareto_kernel.wasm

use std::f64::consts::PI;

struct FastRng {
    state: u64,
}

impl FastRng {
    fn new(seed: u64) -> Self {
        Self {
            state: if seed == 0 { 0x9E3779B97F4A7C15 } else { seed },
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.state = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }

    #[inline]
    fn next_f64(&mut self) -> f64 {
        let v = (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
        if v <= 1e-15 {
            1e-15
        } else if v >= 1.0 - 1e-15 {
            1.0 - 1e-15
        } else {
            v
        }
    }

    #[inline]
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64();
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }

    #[inline]
    fn next_gamma(&mut self, shape: f64, scale: f64) -> f64 {
        if shape <= 0.0 || scale <= 0.0 {
            return 0.0;
        }
        if shape < 1.0 {
            let u = self.next_f64();
            return self.next_gamma(shape + 1.0, scale) * u.powf(1.0 / shape);
        }
        let d = shape - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        for _ in 0..1000 {
            let x = self.next_normal();
            let v_base = 1.0 + c * x;
            if v_base <= 0.0 {
                continue;
            }
            let v = v_base * v_base * v_base;
            let u = self.next_f64();
            let x2 = x * x;
            if u < 1.0 - 0.0331 * x2 * x2 {
                return d * v * scale;
            }
            if u.ln() < 0.5 * x2 + d * (1.0 - v + v.ln()) {
                return d * v * scale;
            }
        }
        shape * scale
    }

    #[inline]
    fn next_poisson(&mut self, lambda: f64) -> u64 {
        if lambda <= 0.0 {
            return 0;
        }
        if lambda < 30.0 {
            let bound = (-lambda).exp();
            let mut k = 0u64;
            let mut prod = 1.0;
            loop {
                k += 1;
                prod *= self.next_f64();
                if prod <= bound || k >= 500 {
                    break;
                }
            }
            return k - 1;
        }
        // Atkinson (1979) exact Poisson rejection sampler for lambda >= 30
        let c = 0.767 - 3.36 / lambda;
        let beta = PI / (3.0 * lambda).sqrt();
        let alpha = beta * lambda;
        let k_const = c.ln() - lambda - beta.ln();
        for _ in 0..500 {
            let u = self.next_f64();
            let x = (alpha - ((1.0 - u) / u).ln()) / beta;
            let n_f = (x + 0.5).floor();
            if n_f < 0.0 {
                continue;
            }
            let n = n_f as u64;
            let v = self.next_f64();
            let y = alpha - beta * x;
            let t = 1.0 + y.exp();
            let lhs = y + (v / (t * t)).ln();
            let rhs = k_const + (n as f64) * lambda.ln() - ln_gamma((n as f64) + 1.0);
            if lhs <= rhs {
                return n;
            }
        }
        (lambda + lambda.sqrt() * self.next_normal()).round().max(0.0) as u64
    }

    #[inline]
    fn next_negative_binomial(&mut self, mean: f64, cv: f64) -> u64 {
        if mean <= 0.0 {
            return 0;
        }
        if cv <= 1e-6 {
            return self.next_poisson(mean);
        }
        let shape = 1.0 / (cv * cv);
        let lambda = self.next_gamma(shape, mean / shape);
        self.next_poisson(lambda)
    }
}

#[inline]
fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    ];
    let zm = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (zm + (i as f64));
    }
    let t = zm + 7.5;
    0.5 * (2.0 * PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
}

#[no_mangle]
pub extern "C" fn wasm_normal_cdf(z: f64) -> f64 {
    let abs_z = z.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.5 * abs_z);
    let erfc_approx = t
        * (-abs_z * abs_z
            - 1.26551223
            + t * (1.00002368
                + t * (0.37409196
                    + t * (0.09678418
                        + t * (-0.18628806
                            + t * (0.27886807
                                + t * (-1.13520398
                                    + t * (1.48851587
                                        + t * (-0.82215223 + t * 0.17087277)))))))))
            .exp();
    if z >= 0.0 {
        1.0 - 0.5 * erfc_approx
    } else {
        0.5 * erfc_approx
    }
}

#[no_mangle]
pub extern "C" fn wasm_simulate_welch_power(
    n1: u32,
    n2: u32,
    diff: f64,
    sd1: f64,
    sd2: f64,
    margin: f64,
    z_crit: f64,
    two_sided: u32,
    sims: u32,
    seed: u64,
) -> f64 {
    if n1 < 2 || n2 < 2 || sims == 0 {
        return 0.0;
    }
    let mut rng = FastRng::new(seed);
    let mut hits = 0u32;
    let nf1 = n1 as f64;
    let nf2 = n2 as f64;

    for _ in 0..sims {
        let mut sum1 = 0.0;
        let mut sumsq1 = 0.0;
        for _ in 0..n1 {
            let x = diff + sd1 * rng.next_normal();
            sum1 += x;
            sumsq1 += x * x;
        }
        let mean1 = sum1 / nf1;
        let var1 = ((sumsq1 - nf1 * mean1 * mean1) / (nf1 - 1.0)).max(1e-18);

        let mut sum2 = 0.0;
        let mut sumsq2 = 0.0;
        for _ in 0..n2 {
            let y = sd2 * rng.next_normal();
            sum2 += y;
            sumsq2 += y * y;
        }
        let mean2 = sum2 / nf2;
        let var2 = ((sumsq2 - nf2 * mean2 * mean2) / (nf2 - 1.0)).max(1e-18);

        let se = (var1 / nf1 + var2 / nf2).sqrt();
        let t_stat = (mean1 - mean2 - margin) / se;
        let rejected = if two_sided == 1 {
            t_stat.abs() >= z_crit
        } else {
            t_stat >= z_crit
        };
        if rejected {
            hits += 1;
        }
    }

    (hits as f64) / (sims as f64)
}

/// High-speed Monte Carlo Omnibus Normality Test Power (Jarque-Bera / D'Agostino Skewness-Kurtosis)
/// dist_code: 1 = LogNormal(sigma=param), 2 = Exponential, 3 = Uniform(0,1), 4 = Student-t(df=param)
#[no_mangle]
pub extern "C" fn wasm_simulate_normality_power(
    n: u32,
    dist_code: u32,
    dist_param: f64,
    chi2_crit: f64,
    sims: u32,
    seed: u64,
) -> f64 {
    if n < 6 || sims == 0 {
        return 0.0;
    }
    let mut rng = FastRng::new(seed);
    let nf = n as f64;
    let mut hits = 0u32;
    let mut buf = vec![0.0f64; n as usize];

    for _ in 0..sims {
        let mut sum = 0.0;
        for x_slot in buf.iter_mut() {
            let val = match dist_code {
                1 => (dist_param * rng.next_normal()).exp(),
                2 => -rng.next_f64().ln(),
                3 => rng.next_f64(),
                _ => {
                    let df = dist_param.max(2.0) as u32;
                    let mut chi = 0.0;
                    for _ in 0..df {
                        let z = rng.next_normal();
                        chi += z * z;
                    }
                    rng.next_normal() / (chi / (df as f64)).sqrt().max(1e-9)
                }
            };
            *x_slot = val;
            sum += val;
        }
        let mean = sum / nf;
        let mut m2 = 0.0;
        let mut m3 = 0.0;
        let mut m4 = 0.0;
        for &v in buf.iter() {
            let d = v - mean;
            let d2 = d * d;
            m2 += d2;
            m3 += d2 * d;
            m4 += d2 * d2;
        }
        m2 /= nf;
        m3 /= nf;
        m4 /= nf;
        if m2 > 1e-20 {
            let skew = m3 / m2.powf(1.5);
            let kurt = m4 / (m2 * m2) - 3.0;
            let jb = (nf / 6.0) * (skew * skew + 0.25 * kurt * kurt);
            if jb >= chi2_crit {
                hits += 1;
            }
        }
    }

    (hits as f64) / (sims as f64)
}

/// High-speed Negative Binomial Count RNA-Seq Differential Expression Monte Carlo Kernel
/// Simulates exact Gamma-Poisson counts Y1 ~ NB(depth, cv1^2) and Y2 ~ NB(depth * fc, cv2^2)
/// and evaluates the two-sided NB GLM / Score log-fold-change test at critical threshold z_crit.
#[no_mangle]
pub extern "C" fn wasm_simulate_rnaseq_nb_power(
    n1: u32,
    n2: u32,
    depth: f64,
    fold_change: f64,
    cv1: f64,
    cv2: f64,
    z_crit: f64,
    sims: u32,
    seed: u64,
) -> f64 {
    if n1 < 2 || n2 < 2 || depth <= 0.0 || fold_change <= 0.0 || sims == 0 {
        return 0.0;
    }
    let mut rng = FastRng::new(seed);
    let nf1 = n1 as f64;
    let nf2 = n2 as f64;
    let mu1 = depth;
    let mu2 = depth * fold_change;
    let phi1 = cv1 * cv1;
    let phi2 = cv2 * cv2;
    let mut hits = 0u32;

    for _ in 0..sims {
        let mut sum1 = 0u64;
        for _ in 0..n1 {
            sum1 += rng.next_negative_binomial(mu1, cv1);
        }
        let mut sum2 = 0u64;
        for _ in 0..n2 {
            sum2 += rng.next_negative_binomial(mu2, cv2);
        }
        // Continuity-stabilized group mean counts
        let m1 = ((sum1 as f64) + 0.5) / nf1;
        let m2 = ((sum2 as f64) + 0.5) / nf2;
        let pooled_mu = (nf1 * m1 + nf2 * m2) / (nf1 + nf2);
        let se = ((1.0 / pooled_mu + phi1) / nf1 + (1.0 / pooled_mu + phi2) / nf2).sqrt();
        if se > 1e-12 {
            let z_stat = (m2 / m1).ln().abs() / se;
            if z_stat >= z_crit {
                hits += 1;
            }
        }
    }

    (hits as f64) / (sims as f64)
}
