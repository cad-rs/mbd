//! Linear plants (Adams/Linear's `STATEMAT`): the mechanism linearized
//! about a static equilibrium as a state-space model
//!
//! `ẋ = A·x + B·u`, `y = C·x + D·u`,
//!
//! for control design, and its frequency response (Adams/Vibration's
//! transfer functions, a Bode plot's numbers).
//!
//! - **State** `x = (z, ż)`: the coordinates along the linearization's
//!   basis, then their rates ([`crate::modal`]). The basis is the joints'
//!   null space, so the states are not joint angles. A transfer function
//!   does not depend on them.
//! - **Inputs** `u` ([`PlantInput`]), each a load of unit magnitude per
//!   unit input:
//!   - an effort along a joint coordinate, as a motor's;
//!   - a force at a marker's origin;
//!   - a torque on a marker's body.
//! - **Outputs** `y`, each a measure ([`Argument`], as a force function or
//!   a sensor reads one): a joint coordinate or rate, a distance or its
//!   rate, a marker's displacement, velocity, angle or angular velocity
//!   relative to another.
//!
//! All are deviations from the operating point. With position and rate
//! outputs there is no feedthrough: `D = 0`.
//!
//! `A = [[0, I], [−M⁻¹K, −M⁻¹C]]` from the linearization's reduced mass,
//! damping and stiffness. `B = [[0], [M⁻¹·Nᵀ·Q_u]]` with `Q_u` the loads
//! of the inputs. `C = [∂y/∂q·N, ∂y/∂v·N]`, the position part by
//! extrapolated central differences, the rate part exactly (a rate is
//! linear in the velocities).
//!
//! **Modal truncation** ([`Plant::truncated`]) keeps the plant's lowest few
//! undamped modes ([`crate::truncation`]): `2k` states for `k` modes, in
//! place of two per degree of freedom. A large model's plant for control
//! design, and its frequency and random response, then cost what the modes
//! kept cost.

use std::collections::BTreeSet;

use glam::DVec3;
use serde::{Deserialize, Serialize};

use crate::body::MarkerId;
use crate::driver::DriverSlot;
use crate::dynamics::{argument_value, coordinate_gradient, flatten, point_force, slot_twists, DynamicFrame};
use crate::eigen::{cholesky, ComplexLu, C64};
use crate::error::{codes, MbdError};
use crate::force::{Argument, MarkerAxis};
use crate::joint::JointId;
use crate::kinematics::{KinematicState, Problem, Twist, BODY_TWIST};
use crate::linalg::dot;
use crate::modal::{linearize, motion_linearization, ridders, Linearization, ReferenceFrame, FIRST_STEP};
use crate::system::System;

/// An input of a linear plant: a load of unit magnitude per unit input,
/// applied at the operating point.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "input", rename_all = "snake_case")]
pub enum PlantInput {
    /// An effort along a joint coordinate (N·m about a rotation, N along a
    /// translation), driving the coordinate up: a motor's.
    JointEffort { joint: JointId, slot: DriverSlot },
    /// A force along the world `direction` at `marker`'s origin, on its
    /// body (N per unit input: `direction` need not be a unit vector).
    Force { marker: MarkerId, direction: DVec3 },
    /// A torque about the world `direction` on `marker`'s body.
    Torque { marker: MarkerId, direction: DVec3 },
}

/// A mechanism linearized about a static equilibrium as a state-space
/// model (see the module notes). The matrices are rows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Plant {
    pub linearization: Linearization,
    pub inputs: Vec<PlantInput>,
    pub outputs: Vec<Argument>,
    pub a: Vec<Vec<f64>>,
    pub b: Vec<Vec<f64>>,
    pub c: Vec<Vec<f64>>,
    pub d: Vec<Vec<f64>>,
}

/// The linear plant of `sys` about the static equilibrium `state` at
/// `time` (as [`crate::static_equilibrium`] returns it), from `inputs` to
/// `outputs`. The equilibrium gate is [`linearize`]'s. An input or output
/// on a joint or marker the system lacks is [`codes::DANGLING_JOINT`] or
/// [`codes::DANGLING_MARKER`]. A coordinate the joint does not have is
/// [`codes::SLOT_UNSUPPORTED`]. A zero or non-finite direction is
/// [`codes::BAD_PLANT`].
pub fn linear_plant(
    sys: &System,
    time: f64,
    state: &KinematicState,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    check(sys, inputs, outputs)?;
    let linearization = linearize(sys, time, state)?;
    let rest = vec![Twist::default(); sys.bodies.len()];
    assemble(sys, time, state, &rest, linearization, None, inputs, outputs)
}

/// The linear plant of `sys` about the moving state `frame`, perturbations
/// measured in `reference`: the linearization in motion
/// ([`crate::linearize_in_motion`]) seen from `inputs` to `outputs`, for
/// control design about a steady motion (a rotor at speed, a mechanism on
/// a driven shaft). The state is again `(z, ż)`, and a displacement carries
/// the velocity change the joints impose with it. So a rate output reads
/// `ż` and also the displacement. In a turning frame the transfer
/// functions are those of the motion seen from that frame. Its inputs
/// should then be loads that turn with it, such as joint efforts. Gates as
/// [`linear_plant`]'s and [`crate::linearize_in_motion`]'s.
pub fn linear_plant_in_motion(
    sys: &System,
    frame: &DynamicFrame,
    reference: ReferenceFrame,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    check(sys, inputs, outputs)?;
    let parts = motion_linearization(sys, frame, reference)?;
    let v0 = slot_twists(sys, &frame.velocity);
    assemble(
        sys,
        frame.time,
        &frame.state,
        &v0,
        parts.linearization,
        Some((parts.carried.as_slice(), parts.drift.as_slice())),
        inputs,
        outputs,
    )
}

/// In motion: the velocity each basis displacement carries, and `Ω_z`.
type Motion<'a> = (&'a [Vec<f64>], &'a [Vec<f64>]);

/// A plant from its linearization at pose `state` and per-slot velocity
/// `v0`; in motion, with the velocity each basis displacement carries and
/// `Ω_z` ([`crate::modal`]'s motion parts).
#[allow(clippy::too_many_arguments)]
fn assemble(
    sys: &System,
    time: f64,
    state: &KinematicState,
    v0: &[Twist],
    linearization: Linearization,
    motion: Option<Motion<'_>>,
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> Result<Plant, MbdError> {
    let problem = Problem::new(sys, time, &state.angles);
    let params = &state.params;
    let basis = &linearization.basis;
    let d = basis.len();
    let project = |f: &[f64]| -> Vec<f64> { basis.iter().map(|u| dot(u, f)).collect() };
    let l = mass_factor(&linearization)?;
    let solve = |b: &[f64]| spd_solve(&l, b);
    let a = state_matrix(&l, &linearization);

    // B: the inputs' loads, reduced and through M⁻¹.
    let mut b = vec![vec![0.0; inputs.len()]; 2 * d];
    for (j, input) in inputs.iter().enumerate() {
        let mut q = vec![Twist::default(); problem.n_bodies()];
        match *input {
            PlantInput::JointEffort { joint, slot } => {
                for (s, g) in coordinate_gradient(&problem, params, joint, slot) {
                    q[s].linear += g.linear;
                    q[s].angular += g.angular;
                }
            }
            PlantInput::Force { marker, direction } => {
                let at = problem.marker_point(params, marker);
                point_force(&problem, params, &mut q, marker, at, direction);
            }
            PlantInput::Torque { marker, direction } => {
                let s = problem.slot_of[&sys.markers[&marker].body];
                q[s].angular += direction;
            }
        }
        let accel = solve(&project(&flatten(&problem, &q)));
        for i in 0..d {
            b[d + i][j] = accel[i];
        }
    }

    // C: each output's gradient, by position then rate, over the tangent
    // columns the outputs read (their markers' bodies), then along the
    // basis. Differencing along each basis vector instead would retract
    // every body d times over for the handful of columns that count.
    let at = |p: &[f64], v: &[Twist]| -> Vec<f64> {
        outputs.iter().map(|o| argument_value(&problem, p, v, o)).collect()
    };
    let read = read_columns(sys, &problem, outputs);
    let unit = |c: usize, h: f64| -> Vec<f64> {
        let mut x = vec![0.0; problem.n_cols];
        x[c] = h;
        x
    };
    // v₀ + x for a tangent vector x.
    let moving = |x: &[f64]| -> Vec<Twist> {
        v0.iter()
            .zip(problem.twists(x))
            .map(|(a, b)| Twist {
                linear: a.linear + b.linear,
                angular: a.angular + b.angular,
            })
            .collect()
    };
    // `∂y/∂v` along a column: rates are linear in the velocities, so a unit
    // step either way is exact, and a position output does not move with
    // them.
    let by_rate: Vec<Vec<f64>> = read
        .iter()
        .map(|&c| {
            let (forward, backward) = (at(params, &moving(&unit(c, 1.0))), at(params, &moving(&unit(c, -1.0))));
            forward.iter().zip(&backward).map(|(f, b)| 0.5 * (f - b)).collect()
        })
        .collect();
    // A joint coordinate's gradient is exact (the jets that give a joint
    // effort its direction, as in B); the other outputs' by Ridders, whose
    // few 1e-10 would grow by the cancellation in a long chain's response
    // at its far end.
    let exact: Vec<Option<Vec<f64>>> = outputs
        .iter()
        .map(|output| {
            let Argument::JointCoordinate { joint, slot } = *output else {
                return None;
            };
            let mut g = vec![0.0; problem.n_cols];
            for (s, t) in coordinate_gradient(&problem, params, joint, slot) {
                if let Some(b) = problem.col_of[s] {
                    g[b..b + BODY_TWIST].copy_from_slice(&t.to_array());
                }
            }
            Some(g)
        })
        .collect();
    let differenced = exact.iter().any(Option::is_none);
    let by_pose: Vec<Vec<f64>> = read
        .iter()
        .map(|&c| {
            let mut column = if differenced {
                ridders(FIRST_STEP, |h| {
                    let plus = at(&problem.retract(params, &unit(c, h)), v0);
                    let minus = at(&problem.retract(params, &unit(c, -h)), v0);
                    Ok(plus.iter().zip(&minus).map(|(p, m)| (p - m) / (2.0 * h)).collect())
                })?
            } else {
                vec![0.0; outputs.len()]
            };
            for (value, g) in column.iter_mut().zip(&exact) {
                if let Some(g) = g {
                    *value = g[c];
                }
            }
            Ok(column)
        })
        .collect::<Result<_, MbdError>>()?;
    // A gradient (per read column, per output) along a tangent vector.
    let along = |gradient: &[Vec<f64>], x: &[f64]| -> Vec<f64> {
        let mut y = vec![0.0; outputs.len()];
        for (g, &c) in gradient.iter().zip(&read) {
            y.iter_mut().zip(g).for_each(|(y, g)| *y += g * x[c]);
        }
        y
    };
    let rates: Vec<Vec<f64>> = basis.iter().map(|u| along(&by_rate, u)).collect();
    let mut c = vec![vec![0.0; 2 * d]; outputs.len()];
    for (k, u) in basis.iter().enumerate() {
        let mut pose = along(&by_pose, u);
        // In motion the velocity perturbation is N·w + P·z with
        // w = ż − Ω_z·z: a displacement also reads ∂y/∂v·(P − N·Ω_z).
        if let Some((carried, drift)) = motion {
            let carry = along(&by_rate, &carried[k]);
            for (o, value) in pose.iter_mut().enumerate() {
                *value += carry[o] - (0..d).map(|a| rates[a][o] * drift[a][k]).sum::<f64>();
            }
        }
        for (o, row) in c.iter_mut().enumerate() {
            row[k] = pose[o];
            row[d + k] = rates[k][o];
        }
    }
    let feedthrough = vec![vec![0.0; inputs.len()]; outputs.len()];
    Ok(Plant {
        linearization,
        inputs: inputs.to_vec(),
        outputs: outputs.to_vec(),
        a,
        b,
        c,
        d: feedthrough,
    })
}

/// The tangent columns `outputs` read, ascending: those of the free bodies
/// carrying their markers (a joint's two, or the two a distance is
/// measured between).
fn read_columns(sys: &System, problem: &Problem, outputs: &[Argument]) -> Vec<usize> {
    let mut columns = BTreeSet::new();
    for output in outputs {
        let mut markers = output.markers();
        if let Some((joint, _)) = output.joint() {
            let j = &sys.joints[&joint];
            markers.extend([j.marker1, j.marker2]);
        }
        for marker in markers {
            let slot = problem.slot_of[&sys.markers[&marker].body];
            if let Some(b) = problem.col_of[slot] {
                columns.extend(b..b + BODY_TWIST);
            }
        }
    }
    columns.into_iter().collect()
}

/// The lower Cholesky factor of a linearization's reduced mass.
fn mass_factor(linearization: &Linearization) -> Result<Vec<Vec<f64>>, MbdError> {
    cholesky(&linearization.mass).ok_or_else(|| {
        MbdError::new(
            codes::DYNAMICS_SINGULAR,
            format!("linear plant at t = {}: a motion the joints allow carries no inertia", linearization.time),
            "give every free body positive mass and inertia about every axis it can turn about",
        )
    })
}

/// `A = [[0, I], [−M⁻¹K, −M⁻¹C]]` of a linearization, `l` its mass's
/// Cholesky factor. The lower rows are `−M⁻¹·[K C]`, solved for all
/// `2d` columns at once by row operations, which run along memory (a
/// column at a time, the back substitution would stride down `l`).
fn state_matrix(l: &[Vec<f64>], linearization: &Linearization) -> Vec<Vec<f64>> {
    let d = l.len();
    let mut lower: Vec<Vec<f64>> = linearization
        .stiffness
        .iter()
        .zip(&linearization.damping)
        .map(|(k, c)| k.iter().chain(c).map(|v| -v).collect())
        .collect();
    spd_solve_rows(l, &mut lower);
    let mut a: Vec<Vec<f64>> = (0..d)
        .map(|i| {
            let mut row = vec![0.0; 2 * d];
            row[d + i] = 1.0;
            row
        })
        .collect();
    a.extend(lower);
    a
}

impl Plant {
    /// The plant kept to its `count` lowest undamped modes: the modal
    /// truncation of [`Linearization::truncated`], seen from the same inputs
    /// and outputs. With `static_correction`, one residual mode per input
    /// joins them (see [`crate::truncation`]), so the static response to
    /// each input stays the whole plant's (with a symmetric stiffness, and
    /// in its flexible part where there are free motions). Its state is
    /// `(η, η̇)`, the coordinates along the shapes kept and their rates, and
    /// its linearization the truncated one. The truncation is the Galerkin
    /// projection `z = Φ·η` of the whole plant, so with every mode kept its
    /// transfer functions are the whole's. With fewer, the modes left out no
    /// longer respond dynamically: a transfer function is close to the
    /// whole's below the last mode kept, and without the correction it also
    /// misses their static share. A `count` past the degrees of freedom
    /// keeps every mode. For a plant as [`linear_plant`] and
    /// [`linear_plant_in_motion`] make it (its `B` loads only the
    /// accelerations). The gates are [`Linearization::truncated`]'s; with
    /// the correction, a stiffness singular beside the modes kept (a free
    /// motion left out) is [`codes::BAD_PLANT`].
    pub fn truncated(&self, count: usize, static_correction: bool) -> Result<Plant, MbdError> {
        let whole = &self.linearization;
        let d = whole.mass.len();
        // The inputs' generalized loads, `M` times B's lower half
        // (`M⁻¹·Nᵀ·Q_u`).
        let loads: Vec<Vec<f64>> = (0..self.inputs.len())
            .map(|j| {
                let accel: Vec<f64> = (0..d).map(|i| self.b[d + i][j]).collect();
                whole.mass.iter().map(|row| dot(row, &accel)).collect()
            })
            .collect();
        let mut shapes = whole.undamped_shapes(count)?;
        if static_correction {
            let residual = whole.residual_shapes(&shapes, &loads)?;
            shapes.extend(residual);
        }
        let linearization = whole.restricted(&shapes);
        let k = shapes.len();
        let l = mass_factor(&linearization)?;
        let a = state_matrix(&l, &linearization);
        // B: the loads along the shapes, through the truncated mass.
        let mut b = vec![vec![0.0; self.inputs.len()]; 2 * k];
        for (j, load) in loads.iter().enumerate() {
            let along: Vec<f64> = shapes.iter().map(|x| dot(x, load)).collect();
            for (i, v) in spd_solve(&l, &along).into_iter().enumerate() {
                b[k + i][j] = v;
            }
        }
        // C: the position and rate parts, each along the shapes.
        let c = self
            .c
            .iter()
            .map(|row| {
                let (pose, rate) = row.split_at(d);
                let along = |part: &[f64]| shapes.iter().map(|x| dot(part, x)).collect::<Vec<f64>>();
                along(pose).into_iter().chain(along(rate)).collect()
            })
            .collect();
        Ok(Plant {
            linearization,
            inputs: self.inputs.clone(),
            outputs: self.outputs.clone(),
            a,
            b,
            c,
            d: self.d.clone(),
        })
    }

    /// The frequency response at `omega` (rad/s): `C·(iω·I − A)⁻¹·B + D`,
    /// per output and input `[re, im]` (an output's amplitude and phase per
    /// unit input oscillating as `e^{iωt}`). At `omega = 0` it is the static
    /// gain, where the plant has one.
    pub fn frequency_response(&self, omega: f64) -> Vec<Vec<[f64; 2]>> {
        let n = self.a.len();
        let shifted: Vec<Vec<C64>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| {
                        let diagonal = if i == j { C64::new(0.0, omega) } else { C64::ZERO };
                        diagonal - C64::real(self.a[i][j])
                    })
                    .collect()
            })
            .collect();
        let lu = ComplexLu::new(shifted);
        let columns: Vec<Vec<C64>> = (0..self.inputs.len())
            .map(|j| lu.solve(&self.b.iter().map(|row| C64::real(row[j])).collect::<Vec<_>>()))
            .collect();
        self.c
            .iter()
            .zip(&self.d)
            .map(|(c_row, d_row)| {
                columns
                    .iter()
                    .zip(d_row)
                    .map(|(x, d)| {
                        let h = c_row.iter().zip(x).fold(C64::real(*d), |acc, (c, v)| acc + v.scale(*c));
                        [h.re, h.im]
                    })
                    .collect()
            })
            .collect()
    }
}

impl Plant {
    /// The plant as a MATLAB or GNU Octave script, the counterpart of
    /// Adams/Linear's `STATEMAT` with `FORMAT=MATLAB`. Running it defines:
    /// - `A`, `B`, `C` and `D`;
    /// - the column cell arrays `inputs`, `outputs` and `states` (names) and
    ///   `input_units` and `output_units` (SI).
    ///
    /// A comment gives the `ss` call that makes a named model of them. See
    /// [`matlab_script`] for the names, the units and the numbers.
    pub fn to_matlab(&self) -> String {
        matlab_script(self.linearization.time, &self.a, &self.b, &self.c, &self.d, &self.inputs, &self.outputs)
    }
}

/// A linear plant as a MATLAB or GNU Octave script: what
/// [`Plant::to_matlab`] writes, from the matrices alone. A study's
/// [`crate::PlantFrame`] carries them, and its analysis the inputs and
/// outputs. The matrices are rows, shaped as [`Plant`] holds them: `A`
/// 2n×2n, `B` 2n×m, `C` p×2n and `D` p×m for `m` inputs and `p` outputs.
///
/// - **Numbers**: each reads back to the same `f64`, positional between
///   1e-4 and 1e6 and with an exponent outside. Non-finite values are
///   written `NaN`, `Inf` and `-Inf`. An empty matrix is `zeros(r, c)`.
/// - **Names** follow the ids, as the CSV columns do:
///   - inputs: `j1.rotation effort`, `m3 force [1 0 0]`, `m3 torque [0 0 1]`;
///   - outputs: `j1.rotation`, `j1.rotation rate`, `m4-m3 distance`,
///     `m4-m3 distance rate`, `time`;
///   - states: `z1 … zn`, then `z1_dot … zn_dot`.
/// - **Units**: `N*m` and `N` for efforts, `rad`, `m`, `rad/s` and `m/s`
///   for outputs. A force or torque along a direction that is not a unit
///   vector has none: one unit of input applies `direction`.
pub fn matlab_script(
    time: f64,
    a: &[Vec<f64>],
    b: &[Vec<f64>],
    c: &[Vec<f64>],
    d: &[Vec<f64>],
    inputs: &[PlantInput],
    outputs: &[Argument],
) -> String {
    let n = a.len() / 2;
    let states: Vec<String> =
        (1..=n).map(|k| format!("z{k}")).chain((1..=n).map(|k| format!("z{k}_dot"))).collect();
    let (input_names, input_units): (Vec<String>, Vec<String>) = inputs.iter().map(input_label).unzip();
    let (output_names, output_units): (Vec<String>, Vec<String>) = outputs.iter().map(output_label).unzip();
    let mut out = String::new();
    out.push_str(&format!(
        "% A linear plant from multibody {}: dx/dt = A*x + B*u, y = C*x + D*u,\n",
        env!("CARGO_PKG_VERSION")
    ));
    out.push_str(&format!(
        "% deviations from the operating point at t = {} s.\n",
        matlab_number(time)
    ));
    out.push_str(&format!(
        "% x = [z; dz/dt], z the {n} coordinates along the joints' null space: not\n\
         % joint angles, and a transfer function does not depend on them.\n"
    ));
    out.push_str(
        "% A named model (MATLAB's Control System Toolbox, Octave's control package):\n\
         %   sys = ss(A, B, C, D, 'InputName', inputs, 'OutputName', outputs, 'StateName', states);\n\
         % MATLAB also takes 'InputUnit', input_units, 'OutputUnit', output_units.\n",
    );
    for (name, rows, columns) in [
        ("A", a, 2 * n),
        ("B", b, inputs.len()),
        ("C", c, 2 * n),
        ("D", d, inputs.len()),
    ] {
        out.push_str(&matlab_matrix(name, rows, columns));
    }
    for (name, items) in [
        ("inputs", &input_names),
        ("outputs", &output_names),
        ("states", &states),
        ("input_units", &input_units),
        ("output_units", &output_units),
    ] {
        out.push_str(&matlab_cells(name, items));
    }
    out
}

/// A real number that reads back to the same bits.
fn matlab_number(x: f64) -> String {
    if x.is_nan() {
        "NaN".into()
    } else if x.is_infinite() {
        if x > 0.0 { "Inf" } else { "-Inf" }.into()
    } else if x == 0.0 || (1e-4..1e6).contains(&x.abs()) {
        format!("{x}")
    } else {
        format!("{x:e}")
    }
}

/// `name = [...];`, one row per line, or `zeros(r, c)` when empty.
fn matlab_matrix(name: &str, rows: &[Vec<f64>], columns: usize) -> String {
    if rows.is_empty() || columns == 0 {
        return format!("{name} = zeros({}, {columns});\n", rows.len());
    }
    let mut out = format!("{name} = [\n");
    for row in rows {
        let entries: Vec<String> = row.iter().map(|x| matlab_number(*x)).collect();
        out.push_str(&format!("  {}\n", entries.join(", ")));
    }
    out.push_str("];\n");
    out
}

/// `name = {'a'; 'b'};`, a column of quoted strings.
fn matlab_cells(name: &str, items: &[String]) -> String {
    if items.is_empty() {
        return format!("{name} = cell(0, 1);\n");
    }
    let quoted: Vec<String> = items.iter().map(|s| format!("'{}'", s.replace('\'', "''"))).collect();
    format!("{name} = {{{}}};\n", quoted.join("; "))
}

fn slot_name(slot: DriverSlot) -> &'static str {
    match slot {
        DriverSlot::Rotation => "rotation",
        DriverSlot::Translation => "translation",
    }
}

fn input_label(input: &PlantInput) -> (String, String) {
    let direction = |d: DVec3| format!("[{} {} {}]", matlab_number(d.x), matlab_number(d.y), matlab_number(d.z));
    let per_unit = |d: DVec3, unit: &str| if (d.length() - 1.0).abs() <= 1e-12 { unit.into() } else { String::new() };
    match *input {
        PlantInput::JointEffort { joint, slot } => (
            format!("j{}.{} effort", joint.0, slot_name(slot)),
            match slot {
                DriverSlot::Rotation => "N*m",
                DriverSlot::Translation => "N",
            }
            .into(),
        ),
        PlantInput::Force { marker, direction: d } => {
            (format!("m{} force {}", marker.0, direction(d)), per_unit(d, "N"))
        }
        PlantInput::Torque { marker, direction: d } => {
            (format!("m{} torque {}", marker.0, direction(d)), per_unit(d, "N*m"))
        }
    }
}

fn output_label(output: &Argument) -> (String, String) {
    let unit = |slot: DriverSlot, rotation: &str, translation: &str| -> String {
        match slot {
            DriverSlot::Rotation => rotation.into(),
            DriverSlot::Translation => translation.into(),
        }
    };
    match *output {
        Argument::Time => ("time".into(), "s".into()),
        Argument::JointCoordinate { joint, slot } => {
            (format!("j{}.{}", joint.0, slot_name(slot)), unit(slot, "rad", "m"))
        }
        Argument::JointRate { joint, slot } => {
            (format!("j{}.{} rate", joint.0, slot_name(slot)), unit(slot, "rad/s", "m/s"))
        }
        Argument::Distance { marker1, marker2 } => (format!("m{}-m{} distance", marker1.0, marker2.0), "m".into()),
        Argument::DistanceRate { marker1, marker2 } => {
            (format!("m{}-m{} distance rate", marker1.0, marker2.0), "m/s".into())
        }
        Argument::Displacement { marker1, marker2, axis } => {
            (format!("m{}-m{} displacement {}", marker1.0, marker2.0, axis_name(axis)), "m".into())
        }
        Argument::Velocity { marker1, marker2, axis } => {
            (format!("m{}-m{} velocity {}", marker1.0, marker2.0, axis_name(axis)), "m/s".into())
        }
        Argument::Angle { marker1, marker2, axis } => {
            (format!("m{}-m{} angle {}", marker1.0, marker2.0, axis_name(axis)), "rad".into())
        }
        Argument::AngularVelocity { marker1, marker2, axis } => (
            format!("m{}-m{} angular velocity {}", marker1.0, marker2.0, axis_name(axis)),
            "rad/s".into(),
        ),
    }
}

fn axis_name(axis: MarkerAxis) -> &'static str {
    match axis {
        MarkerAxis::X => "x",
        MarkerAxis::Y => "y",
        MarkerAxis::Z => "z",
    }
}

/// The inputs' and outputs' references and numbers.
fn check(sys: &System, inputs: &[PlantInput], outputs: &[Argument]) -> Result<(), MbdError> {
    let marker = |m: MarkerId, what: &str| -> Result<(), MbdError> {
        if sys.markers.contains_key(&m) {
            Ok(())
        } else {
            Err(MbdError::new(
                codes::DANGLING_MARKER,
                format!("linear plant: the {what} is on missing marker {}", m.0),
                "add the marker before using it",
            ))
        }
    };
    let joint = |j: JointId, slot: DriverSlot, what: &str| -> Result<(), MbdError> {
        let Some(found) = sys.joints.get(&j) else {
            return Err(MbdError::new(
                codes::DANGLING_JOINT,
                format!("linear plant: the {what} is on missing joint {}", j.0),
                "add the joint before using it",
            ));
        };
        if found.kind.drives(slot) {
            Ok(())
        } else {
            Err(MbdError::new(
                codes::SLOT_UNSUPPORTED,
                format!("linear plant: the {what} is on {slot:?}, not a coordinate of {:?} joint {}", found.kind, j.0),
                "use a rotation (revolute, cylindrical, planar) or translation (prismatic, cylindrical) coordinate",
            ))
        }
    };
    for input in inputs {
        match *input {
            PlantInput::JointEffort { joint: j, slot } => joint(j, slot, "input")?,
            PlantInput::Force { marker: m, direction } | PlantInput::Torque { marker: m, direction } => {
                marker(m, "input")?;
                if !(direction.is_finite() && direction.length() > 0.0) {
                    return Err(MbdError::new(
                        codes::BAD_PLANT,
                        format!("linear plant: an input on marker {} has direction {direction}", m.0),
                        "give a load input a finite, nonzero direction",
                    ));
                }
            }
        }
    }
    for output in outputs {
        for m in output.markers() {
            marker(m, "output")?;
        }
        if let Some((j, slot)) = output.joint() {
            joint(j, slot, "output")?;
        }
    }
    Ok(())
}

/// `M⁻¹·B` in place for the rows of `B` (every column at once), `l` the
/// lower Cholesky factor of `M`: `L·Y = B`, then `Lᵀ·X = Y`, each a row
/// minus multiples of the rows solved before it.
fn spd_solve_rows(l: &[Vec<f64>], b: &mut [Vec<f64>]) {
    let n = l.len();
    let less = |row: &mut [f64], f: f64, by: &[f64]| {
        if f != 0.0 {
            row.iter_mut().zip(by).for_each(|(r, v)| *r -= f * v);
        }
    };
    for (i, li) in l.iter().enumerate() {
        let (solved, rest) = b.split_at_mut(i);
        let row = &mut rest[0];
        for (y, &f) in solved.iter().zip(li) {
            less(row, f, y);
        }
        row.iter_mut().for_each(|v| *v /= li[i]);
    }
    for i in (0..n).rev() {
        let (head, solved) = b.split_at_mut(i + 1);
        let row = &mut head[i];
        for (k, x) in solved.iter().enumerate() {
            less(row, l[i + 1 + k][i], x);
        }
        row.iter_mut().for_each(|v| *v /= l[i][i]);
    }
}

/// `M⁻¹·b` with `l` the lower Cholesky factor of `M`.
fn spd_solve(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut y = b.to_vec();
    for i in 0..n {
        let s: f64 = (0..i).map(|k| l[i][k] * y[k]).sum();
        y[i] = (y[i] - s) / l[i][i];
    }
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|k| l[k][i] * y[k]).sum();
        y[i] = (y[i] - s) / l[i][i];
    }
    y
}

