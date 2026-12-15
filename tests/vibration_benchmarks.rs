//! Tier A benchmarks of forced and random vibration (Adams/Vibration) on
//! linear plants, against closed forms:
//! - a sprung, damped slider: the forced response `u/(k − mω² + icω)` with
//!   its phase, and under white noise `σ_x² = W/2ck`, `σ_v² = W/2cm`,
//!   uncorrelated;
//! - the same from a dense band of white noise, integrated;
//! - two masses shaken by correlated forces: `G·S·Gᴴ` entry by entry, and
//!   the white-noise covariance against the band's;
//! - the gates: modes that do not decay, mismatched sizes, densities that
//!   are not Hermitian or not positive, a grid that does not ascend, the
//!   document.

mod common;

use std::f64::consts::{FRAC_PI_2, PI};

use common::*;
use glam::{DQuat, DVec3};
use multibody::*;

type Cx = (f64, f64);

fn mul(a: Cx, b: Cx) -> Cx {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn inv(a: Cx) -> Cx {
    let n = a.0 * a.0 + a.1 * a.1;
    (a.0 / n, -a.1 / n)
}

fn close_cx(got: [f64; 2], want: Cx, tol: f64, what: &str) {
    let scale = want.0.hypot(want.1).max(1e-300);
    assert!((got[0] - want.0).hypot(got[1] - want.1) <= tol * scale, "{what}: {got:?} vs {want:?}");
}

const ALONG_X: fn() -> DQuat = || DQuat::from_rotation_y(FRAC_PI_2);

/// A slider of mass `m` on X with a spring `k` and a damper `c` on its
/// coordinate; the plant from a force on it to its position and rate.
fn slider(m: f64, k: f64, c: f64) -> Plant {
    let body = part(2, m, DVec3::ZERO, DVec3::splat(0.01), DVec3::ZERO, DQuat::IDENTITY);
    let mut sys = jointed("slider", JointKind::Prismatic, None, body, (ALONG_X(), ALONG_X()));
    sys.add_force(ForceElement::JointSpringDamper {
        id: ForceId(5),
        name: "spring".into(),
        joint: JointId(1),
        slot: DriverSlot::Translation,
        stiffness: k,
        damping: c,
        free_value: 0.0,
        preload: 0.0,
    })
    .unwrap();
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let slot = (JointId(1), DriverSlot::Translation);
    linear_plant(
        &sys,
        eq.time,
        &eq.state,
        &[PlantInput::JointEffort { joint: slot.0, slot: slot.1 }],
        &[
            Argument::JointCoordinate { joint: slot.0, slot: slot.1 },
            Argument::JointRate { joint: slot.0, slot: slot.1 },
        ],
    )
    .unwrap()
}

/// A force `a·cos(ωt + φ)` on the slider moves it by
/// `a·e^{iφ}/(k − mω² + icω)`, and its rate is `iω` times that.
#[test]
fn a_shaken_slider_follows_its_receptance() {
    let (m, k, c) = (2.0, 800.0, 6.0);
    let plant = slider(m, k, c);
    let (a, phase) = (3.0_f64, 0.7_f64);
    let u = (a * phase.cos(), a * phase.sin());
    for omega in [0.0, 5.0, (k / m).sqrt(), 60.0] {
        let y = plant.forced_response(omega, &[[u.0, u.1]]).unwrap();
        let x = mul(u, inv((k - m * omega * omega, c * omega)));
        close_cx(y[0], x, 1e-9, &format!("position at {omega}"));
        close_cx(y[1], mul((0.0, omega), x), 1e-9, &format!("rate at {omega}"));
    }
    // At resonance the response lags the force by a quarter turn.
    let w = (k / m).sqrt();
    let y = plant.forced_response(w, &[[1.0, 0.0]]).unwrap();
    close(y[0][1].atan2(y[0][0]), -FRAC_PI_2, 1e-9, "phase at resonance");
}

/// White noise of intensity `W` on the slider gives `σ_x² = W/(2ck)`,
/// `σ_v² = W/(2cm)` and no correlation between them, exactly; the same
/// band of white noise, integrated on a dense grid, approaches it.
#[test]
fn white_noise_on_a_slider_has_its_closed_form_variance() {
    let (m, k, c) = (2.0, 800.0, 6.0);
    let plant = slider(m, k, c);
    let w = 0.8;
    let cov = plant.white_noise_covariance(&[vec![w]]).unwrap();
    close(cov[0][0], w / (2.0 * c * k), 1e-10, "σ_x²");
    close(cov[1][1], w / (2.0 * c * m), 1e-10, "σ_v²");
    assert!(cov[0][1].abs() < 1e-12 * cov[1][1] && cov[1][0] == cov[0][1], "{cov:?}");

    // One-sided density per rad/s S = W/π, out to 50 times resonance.
    let s = w / PI;
    let wn = (k / m).sqrt();
    let grid: Vec<f64> = (0..=200_000).map(|i| i as f64 * 50.0 * wn / 200_000.0).collect();
    let densities: Vec<Vec<Vec<[f64; 2]>>> = grid.iter().map(|_| vec![vec![[s, 0.0]]]).collect();
    let band = plant.random_response(&grid, &densities).unwrap();
    for i in [1000, 5000, 9000] {
        let omega = grid[i];
        let h = inv((k - m * omega * omega, c * omega));
        let at = band.psd[i][0][0];
        close(at[0], s * (h.0 * h.0 + h.1 * h.1), 1e-9, &format!("the position's density at {omega}"));
        assert!(at[1].abs() <= 1e-15 * at[0], "a density is real: {at:?}");
    }
    // The band misses the tail beyond 50·ω_n, about S/(3m²Ω³) of position.
    close(band.covariance[0][0], cov[0][0], 2e-4, "σ_x² from the band");
    close(band.rms[0], cov[0][0].sqrt(), 1e-4, "RMS position");
    close(band.covariance[1][1], cov[1][1], 3e-3, "σ_v² from the band");
}

/// Two masses on springs and dampers along X (the ground, spring 1, mass
/// 1, spring 2, mass 2), each pushed by its own force; the forces are
/// correlated. The outputs' density is `G·S·Gᴴ` entry by entry, and the
/// white-noise covariance is what a dense band of the same noise
/// integrates to.
#[test]
fn correlated_forces_on_two_masses() {
    let (m1, m2, k1, k2, c1, c2) = (1.5, 0.7, 400.0, 250.0, 3.0, 0.8);
    let mut sys = System::new("two masses");
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, m1, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(1.0, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    sys.add_body(part(3, m2, DVec3::ZERO, DVec3::splat(0.01), DVec3::new(2.2, 0.0, 0.0), DQuat::IDENTITY))
        .unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, ALONG_X());
    marker(&mut sys, 2, 2, DVec3::ZERO, ALONG_X());
    marker(&mut sys, 3, 1, DVec3::ZERO, ALONG_X());
    marker(&mut sys, 4, 3, DVec3::ZERO, ALONG_X());
    joint(&mut sys, 1, JointKind::Prismatic, 1, 2);
    joint(&mut sys, 2, JointKind::Prismatic, 3, 4);
    for (id, a, b, k, c, l0) in [(11, 1, 2, k1, c1, 1.0), (12, 2, 4, k2, c2, 1.2)] {
        sys.add_force(ForceElement::SpringDamper {
            id: ForceId(id),
            name: format!("spring{id}"),
            marker1: MarkerId(a),
            marker2: MarkerId(b),
            stiffness: k,
            damping: c,
            free_length: l0,
            preload: 0.0,
        })
        .unwrap();
    }
    let eq = static_equilibrium(&sys, 0.0, None).unwrap();
    let push = |m: u64| PlantInput::Force {
        marker: MarkerId(m),
        direction: DVec3::X,
    };
    let at = |j: u64| Argument::JointCoordinate {
        joint: JointId(j),
        slot: DriverSlot::Translation,
    };
    let plant = linear_plant(&sys, eq.time, &eq.state, &[push(2), push(4)], &[at(1), at(2), at(2)]).unwrap();

    // S_u = [[s1, ρ√(s1 s2)·e^{iθ}], [conj, s2]].
    let (s1, s2, rho, theta) = (0.5_f64, 0.2_f64, 0.6_f64, 0.9_f64);
    let cross = rho * (s1 * s2).sqrt();
    let s_u = vec![
        vec![[s1, 0.0], [cross * theta.cos(), cross * theta.sin()]],
        vec![[cross * theta.cos(), -cross * theta.sin()], [s2, 0.0]],
    ];
    for omega in [2.0, 14.0, 30.0] {
        let g = plant.frequency_response(omega);
        let s = plant.output_psd(omega, &s_u).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                let mut want = (0.0, 0.0);
                for a in 0..2 {
                    for b in 0..2 {
                        let gia = (g[i][a][0], g[i][a][1]);
                        let gjb = (g[j][b][0], -g[j][b][1]);
                        want = {
                            let t = mul(mul(gia, (s_u[a][b][0], s_u[a][b][1])), gjb);
                            (want.0 + t.0, want.1 + t.1)
                        };
                    }
                }
                close_cx(s[i][j], want, 1e-12, &format!("S_y[{i}][{j}] at {omega}"));
            }
        }
        // The two copies of mass 2's position share one density.
        assert_eq!(s[1][1], s[2][2]);
        assert_eq!(s[1][2], s[2][1]);
    }

    // White noise is real: its cross spectrum is the same at every
    // frequency, so it has no imaginary part. W = π·Re S_u, and the band
    // takes the same real densities.
    let w: Vec<Vec<f64>> = s_u.iter().map(|r| r.iter().map(|v| PI * v[0]).collect()).collect();
    let real_u: Vec<Vec<[f64; 2]>> = s_u.iter().map(|r| r.iter().map(|v| [v[0], 0.0]).collect()).collect();
    let cov = plant.white_noise_covariance(&w).unwrap();
    let top = 60.0 * (k1 / m1.min(m2)).sqrt();
    let grid: Vec<f64> = (0..=200_000).map(|i| i as f64 * top / 200_000.0).collect();
    let band = plant.random_response(&grid, &vec![real_u; grid.len()]).unwrap();
    let scale = cov.iter().flatten().fold(0.0_f64, |m, v| m.max(v.abs()));
    for (i, (from_band, exact)) in band.covariance.iter().zip(&cov).enumerate() {
        for (j, (a, b)) in from_band.iter().zip(exact).enumerate() {
            assert!((a - b).abs() <= 2e-4 * scale, "covariance[{i}][{j}]: {a} vs {b}");
        }
    }
    close(cov[1][2], cov[1][1], 1e-12, "a copy correlates fully");
}

/// Modes that do not decay have no steady random response; sizes,
/// densities and grids are checked; the response serializes.
#[test]
fn vibration_gates_and_document() {
    let torque = PlantInput::JointEffort {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    let angle = Argument::JointCoordinate {
        joint: JointId(1),
        slot: DriverSlot::Rotation,
    };
    // An undamped pendulum, and an inverted one.
    for theta in [0.0, PI] {
        let sys = pendulum(theta);
        let eq = static_equilibrium(&sys, 0.0, None).unwrap();
        let plant = linear_plant(&sys, eq.time, &eq.state, &[torque], &[angle]).unwrap();
        let err = plant.white_noise_covariance(&[vec![1.0]]).unwrap_err();
        assert_eq!(err.code, codes::UNBOUNDED_RESPONSE, "{err}");
        // The forced response is still there off resonance.
        assert!(plant.forced_response(1.0, &[[1.0, 0.0]]).is_ok());
    }

    let plant = slider(2.0, 800.0, 6.0);
    let code = |r: Result<(), MbdError>| r.unwrap_err().code;
    assert_eq!(code(plant.forced_response(1.0, &[]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.forced_response(-1.0, &[[1.0, 0.0]]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.white_noise_covariance(&[vec![1.0, 0.0]]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.white_noise_covariance(&[vec![f64::NAN]]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.output_psd(1.0, &[vec![[-1.0, 0.0]]]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.output_psd(1.0, &[vec![[1.0, 0.5]]]).map(drop)), codes::BAD_PLANT);
    let one = vec![vec![[1.0, 0.0]]];
    assert_eq!(code(plant.random_response(&[1.0, 1.0], &[one.clone(), one.clone()]).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.random_response(&[1.0], std::slice::from_ref(&one)).map(drop)), codes::BAD_PLANT);
    assert_eq!(code(plant.random_response(&[1.0, 2.0], std::slice::from_ref(&one)).map(drop)), codes::BAD_PLANT);

    let band = plant.random_response(&[1.0, 2.0, 4.0], &[one.clone(), one.clone(), one]).unwrap();
    let back: RandomResponse = serde_json::from_str(&serde_json::to_string(&band).unwrap()).unwrap();
    assert_eq!(back, band);
}
