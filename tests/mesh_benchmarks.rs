//! Tier A benchmarks of closed triangle meshes in contact (node contact
//! under a pressure law): a meshed block resting flat sinks to the
//! foundation depth `m·g/(k·A)` however it is triangulated; a non-convex
//! arch rests on its legs alone; a ball pressed into a meshed slab
//! converges to the elastic foundation's closed form as the mesh refines;
//! a ball settles in a meshed V-groove on both faces, and rolls on a meshed
//! floor at the closed form; a block on a meshed
//! block (both ways) and a box on a meshed floor rest at the foundation
//! depth; a meshed block slides at the Coulomb rate; the data gates and
//! the document form.

mod common;

use std::collections::HashMap;

use common::*;
use glam::{DMat3, DQuat, DVec2, DVec3};
use multibody::*;

type Triangles = Vec<[usize; 3]>;

/// The surface of the filled cells of the lattice whose planes lie at
/// `xs`, `ys`, `zs` (ascending): a closed, outward mesh, every face cut
/// into the lattice's rectangles (no two filled cells may share only an
/// edge).
fn lattice(xs: &[f64], ys: &[f64], zs: &[f64], filled: impl Fn(usize, usize, usize) -> bool) -> (Vec<DVec3>, Triangles) {
    let dims = [xs.len() - 1, ys.len() - 1, zs.len() - 1];
    let full = |i: isize, j: isize, k: isize| {
        i >= 0
            && j >= 0
            && k >= 0
            && (i as usize) < dims[0]
            && (j as usize) < dims[1]
            && (k as usize) < dims[2]
            && filled(i as usize, j as usize, k as usize)
    };
    let mut index: HashMap<[usize; 3], usize> = HashMap::new();
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut at = |p: [usize; 3]| {
        *index.entry(p).or_insert_with(|| {
            vertices.push(DVec3::new(xs[p[0]], ys[p[1]], zs[p[2]]));
            vertices.len() - 1
        })
    };
    for i in 0..dims[0] {
        for j in 0..dims[1] {
            for k in 0..dims[2] {
                if !filled(i, j, k) {
                    continue;
                }
                let (si, sj, sk) = (i as isize, j as isize, k as isize);
                let faces: [(bool, [[usize; 3]; 4]); 6] = [
                    (!full(si + 1, sj, sk), [[i + 1, j, k], [i + 1, j + 1, k], [i + 1, j + 1, k + 1], [i + 1, j, k + 1]]),
                    (!full(si - 1, sj, sk), [[i, j, k], [i, j, k + 1], [i, j + 1, k + 1], [i, j + 1, k]]),
                    (!full(si, sj + 1, sk), [[i, j + 1, k], [i, j + 1, k + 1], [i + 1, j + 1, k + 1], [i + 1, j + 1, k]]),
                    (!full(si, sj - 1, sk), [[i, j, k], [i + 1, j, k], [i + 1, j, k + 1], [i, j, k + 1]]),
                    (!full(si, sj, sk + 1), [[i, j, k + 1], [i + 1, j, k + 1], [i + 1, j + 1, k + 1], [i, j + 1, k + 1]]),
                    (!full(si, sj, sk - 1), [[i, j, k], [i, j + 1, k], [i + 1, j + 1, k], [i + 1, j, k]]),
                ];
                for (open, quad) in faces {
                    if open {
                        let [a, b, c, d] = quad.map(&mut at);
                        triangles.push([a, b, c]);
                        triangles.push([a, c, d]);
                    }
                }
            }
        }
    }
    (vertices, triangles)
}

/// `n + 1` planes evenly from `from` to `to`.
fn even(from: f64, to: f64, n: usize) -> Vec<f64> {
    (0..=n).map(|k| from + (to - from) * k as f64 / n as f64).collect()
}

/// The surface of the filled cells of a `dims` lattice of `cell`-sized
/// boxes, its corner at `origin`.
fn voxels(dims: [usize; 3], cell: DVec3, origin: DVec3, filled: impl Fn(usize, usize, usize) -> bool) -> (Vec<DVec3>, Triangles) {
    let axis = |k: usize| even(origin[k], origin[k] + dims[k] as f64 * cell[k], dims[k]);
    lattice(&axis(0), &axis(1), &axis(2), filled)
}

/// A block `ly` wide and `lz` deep below `z = 0`, its top cut by a 90°
/// V-groove along X — faces at 45° down to the groove's line at
/// `y = 0, z = −depth` — from `x0` to `x1`: the lattice's columns squashed
/// so the top follows the V, its planes `ys` across (through `0` and
/// `±depth`, where the V bends).
fn groove(x0: f64, x1: f64, nx: usize, ys: &[f64], depth: f64, lz: f64) -> (Vec<DVec3>, Triangles) {
    let (mut vertices, triangles) = lattice(&even(x0, x1, nx), ys, &[-lz, -0.5 * lz, 0.0], |_, _, _| true);
    for v in &mut vertices {
        let g = depth * (1.0 - v.y.abs() / depth).max(0.0);
        v.z -= (v.z + lz) / lz * g;
    }
    (vertices, triangles)
}

/// A block of `size` centred on the origin, `cells` to a side.
fn block(size: DVec3, cells: [usize; 3]) -> (Vec<DVec3>, Triangles) {
    let cell = size / DVec3::new(cells[0] as f64, cells[1] as f64, cells[2] as f64);
    voxels(cells, cell, -0.5 * size, |_, _, _| true)
}

/// A linear pressure law of stiffness `k` (N/m³): undamped, so statics
/// see the spring alone.
fn pressure(k: f64) -> Impact {
    Impact {
        stiffness: k,
        exponent: 1.0,
        damping: 0.0,
        damping_depth: 1.0e-6,
    }
}

fn contact(first: ContactGeometry, second: ContactGeometry, impact: Impact, friction: Option<ContactFriction>) -> ForceElement {
    ForceElement::Contact {
        id: ForceId(10),
        name: "contact".into(),
        first,
        second,
        impact,
        friction,
    }
}

/// The ground (marker 1, the world XY plane, and marker 3 at `fixed`) and
/// one free body of mass [`M`] at `at`, its marker 2 at its origin.
fn rig(gravity: bool, at: DVec3, fixed: DVec3) -> System {
    let mut sys = System::new("mesh");
    if gravity {
        sys.gravity = Some(DVec3::new(0.0, 0.0, -G));
    }
    sys.add_body(ground()).unwrap();
    sys.add_body(part(2, M, DVec3::ZERO, DVec3::splat(0.01), at, DQuat::IDENTITY)).unwrap();
    marker(&mut sys, 1, 1, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 2, 2, DVec3::ZERO, DQuat::IDENTITY);
    marker(&mut sys, 3, 1, fixed, DQuat::IDENTITY);
    sys
}

fn plane() -> ContactGeometry {
    ContactGeometry::Plane { marker: MarkerId(1) }
}

fn mesh(marker: u64, (vertices, triangles): (Vec<DVec3>, Triangles)) -> ContactGeometry {
    ContactGeometry::Mesh {
        marker: MarkerId(marker),
        vertices,
        triangles,
    }
}

/// The loads at the static equilibrium of `sys`, and body 2's height.
fn at_rest(sys: &System) -> (Vec<ContactLoad>, f64) {
    let rest = static_equilibrium(sys, 0.0, None).unwrap();
    let frame = forward_dynamics(sys, 0.0, &rest.state, &std::collections::BTreeMap::new()).unwrap();
    (frame.contacts(sys).unwrap(), rest.state.body_pose(BodyId(2)).unwrap().0.z)
}

/// A meshed block resting flat on a plane sinks to the foundation depth
/// `m·g/(k·A)` — Hertzian, `(m·g/(k·A))^(1/e)` — whether each face is cut
/// into an 8×8 lattice or into two triangles: a flat face pressed square
/// carries exactly its area, the walls' triangles nothing. The coarse one
/// rests on four corners, unequally (its triangles' thirds).
#[test]
fn a_meshed_block_rests_flat_at_the_foundation_depth() {
    let size = DVec3::new(0.2, 0.2, 0.1);
    let area = size.x * size.y;
    for (cells, points) in [([8, 8, 4], 81), ([1, 1, 1], 4)] {
        for (impact, e) in [(pressure(1.0e7), 1.0), (Impact { exponent: 1.5, ..pressure(1.0e9) }, 1.5)] {
            let depth = (M * G / (impact.stiffness * area)).powf(1.0 / e);
            let mut sys = rig(true, DVec3::new(0.0, 0.0, 0.5 * size.z), DVec3::ZERO);
            sys.add_force(contact(mesh(2, block(size, cells)), plane(), impact, None)).unwrap();
            let (loads, z) = at_rest(&sys);
            close(z, 0.5 * size.z - depth, 1.0e-9, "foundation depth");
            let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
            assert_eq!(carrying.len(), points, "{cells:?}");
            close(carrying.iter().map(|l| l.share).sum::<f64>(), area, 1.0e-12, "the bottom's area");
            close(carrying.iter().map(|l| l.normal_force).sum::<f64>(), M * G, 1.0e-9, "the weight");
        }
    }
}

/// A non-convex arch rests on its two legs alone, at `m·g/(k·A_legs)`:
/// its opening carries nothing (its convex hull would rest on the whole
/// footprint).
#[test]
fn an_arch_rests_on_its_two_legs() {
    let cell = 0.04;
    // Five cells along X, two deep, three high; legs the outer columns.
    let mut arch = voxels([5, 2, 3], DVec3::splat(cell), DVec3::ZERO, |i, _, k| k == 2 || i == 0 || i == 4);
    for v in &mut arch.0 {
        *v -= DVec3::new(2.5 * cell, cell, 0.0);
    }
    let legs = 2.0 * cell * 2.0 * cell;
    let k = 1.0e7;
    let mut sys = rig(true, DVec3::ZERO, DVec3::ZERO);
    sys.add_force(contact(mesh(2, arch), plane(), pressure(k), None)).unwrap();
    let (loads, z) = at_rest(&sys);
    close(z, -M * G / (k * legs), 1.0e-9, "the legs' foundation depth");
    let carrying: Vec<&ContactLoad> = loads.iter().filter(|l| l.normal_force > 0.0).collect();
    assert!(carrying.iter().all(|l| l.point.x.abs() > 1.4 * cell), "only under the legs");
    close(carrying.iter().map(|l| l.share).sum::<f64>(), legs, 1.0e-12, "the legs' area");
}

/// The elastic foundation under a ball: a rigid ball of radius `R` pressed
/// `δ` into a foundation of stiffness `k` per unit area, each point of it
/// sinking radially by `R − s` at distance `s` from the centre, pushes
/// back with `F = 2π·k·h²·(R·ln(R/h) − δ)`, `h = R − δ` (`≈ π·k·R·δ²`).
fn foundation(k: f64, r: f64, delta: f64) -> f64 {
    let h = r - delta;
    2.0 * std::f64::consts::PI * k * h * h * (r * (r / h).ln() - delta)
}

/// A ball pressed into a meshed slab: the vertices under it carry the
/// pressure over their areas, and as the lattice refines (contact disc
/// 1 cm across: cells 4, 2, 1 and 0.5 mm) the force converges to the
/// foundation's closed form, the error falling at least fourfold per
/// halving.
#[test]
fn a_ball_on_a_meshed_slab_converges_to_the_foundation_integral() {
    let (r, delta, k) = (0.05, 1.0e-3, 1.0e10);
    let exact = foundation(k, r, delta);
    let mut errors = Vec::new();
    for n in [10, 20, 40, 80] {
        let slab = voxels([n, n, 1], DVec3::new(0.04 / n as f64, 0.04 / n as f64, 0.01), DVec3::new(-0.02, -0.02, -0.01), |_, _, _| true);
        let mut sys = rig(false, DVec3::new(0.0, 0.0, r - delta), DVec3::ZERO);
        let ball = ContactGeometry::Sphere {
            marker: MarkerId(2),
            radius: r,
        };
        sys.add_force(contact(ball, mesh(3, slab), pressure(k), None)).unwrap();
        let loads = dynamic_ic(&sys, 0.0).unwrap().contacts(&sys).unwrap();
        let force: DVec3 = loads.iter().map(|l| l.normal_force * l.normal).sum();
        close(force.x, 0.0, 1.0e-12, "no sideways force");
        errors.push((force.z - exact).abs() / exact);
    }
    // Observed: 2.9e-2, 6.5e-3, 7.7e-4, 3.9e-5.
    assert!(errors.windows(2).all(|w| w[1] < 0.25 * w[0]), "converging: {errors:?}");
    assert!(errors[3] < 1.0e-4, "within 1e-4 at 0.5 mm: {errors:?}");
}

/// A ball settles in a meshed V-groove (45° faces, a block's top squashed
/// into the V): centred, on both faces, each pushing along its own normal
/// with the foundation force of its penetration, the two carrying the
/// weight.
#[test]
fn a_ball_rests_in_a_meshed_groove() {
    let (r, k) = (0.02, 2.0e9);
    let depth_v = 0.02;
    let (vertices, triangles) = groove(-0.006, 0.006, 30, &even(-0.03, 0.03, 150), depth_v, 0.04);
    let mut sys = rig(true, DVec3::new(0.0, 1.0e-4, -depth_v + r * 2.0_f64.sqrt() - 2.0e-4), DVec3::ZERO);
    let ball = ContactGeometry::Sphere {
        marker: MarkerId(2),
        radius: r,
    };
    sys.add_force(contact(ball, mesh(3, (vertices, triangles)), pressure(k), None)).unwrap();
    let rest = static_equilibrium(&sys, 0.0, None).unwrap();
    let centre = rest.state.body_pose(BodyId(2)).unwrap().0;
    close(centre.y, 0.0, 1.0e-9, "centred in the groove");
    let frame = forward_dynamics(&sys, 0.0, &rest.state, &std::collections::BTreeMap::new()).unwrap();
    let loads = frame.contacts(&sys).unwrap();
    let side = |s: f64| -> DVec3 { loads.iter().filter(|l| l.point.y * s > 0.0).map(|l| l.normal_force * l.normal).sum() };
    let (left, right) = (side(-1.0), side(1.0));
    close((left + right).z, M * G, 1.0e-9, "the faces carry the weight");
    let s = 0.5_f64.sqrt();
    for (force, normal) in [(left, DVec3::new(0.0, s, s)), (right, DVec3::new(0.0, -s, s))] {
        assert!(force.normalize().dot(normal) > 1.0 - 1.0e-6, "along the face's normal: {force}");
        // The penetration into the face's plane, and the foundation's
        // force for it.
        let delta = r - (centre - DVec3::new(0.0, 0.0, -depth_v)).dot(normal);
        // Observed: 4.6e-4.
        close(force.length(), foundation(k, r, delta), 2.0e-3, "the foundation force");
    }
}

/// A block on a meshed block, pressed both ways (each mesh's vertices
/// into the other, half the area each), and a box on a meshed floor, rest
/// at `m·g/(k·A)`: the floor's lattice is offset half a cell from the
/// footprint's edges, so its vertices' cells tile the footprint.
#[test]
fn blocks_rest_on_a_meshed_floor() {
    let k = 1.0e7;
    let (cell, side, high) = (0.0125, 0.1, 0.05);
    let area = side * side;
    let depth = M * G / (k * area);
    // The floor's lattice lines fall half a cell off the footprint's edges.
    let floor = voxels([24, 24, 2], DVec3::splat(cell), DVec3::new(-12.5 * cell, -12.5 * cell, -2.0 * cell), |_, _, _| true);
    let upper = [
        mesh(2, block(DVec3::new(side, side, high), [8, 8, 4])),
        ContactGeometry::Box {
            marker: MarkerId(2),
            half_extents: DVec3::new(0.5 * side, 0.5 * side, 0.5 * high),
        },
    ];
    for first in upper {
        let mut sys = rig(true, DVec3::new(0.0, 0.0, 0.5 * high), DVec3::ZERO);
        sys.add_force(contact(first, mesh(3, floor.clone()), pressure(k), None)).unwrap();
        let (loads, z) = at_rest(&sys);
        close(z, 0.5 * high - depth, 1.0e-9, "foundation depth");
        let force: DVec3 = loads.iter().map(|l| l.normal_force * l.normal).sum();
        close_v(force, DVec3::new(0.0, 0.0, M * G), 1.0e-9, "the weight, straight up");
    }
}

/// A meshed block sliding on a plane slows at `μ·g`, its vertices'
/// friction summing to the Coulomb force.
#[test]
fn a_meshed_block_slides_at_the_coulomb_rate() {
    let (k, mu) = (1.0e8, 0.25);
    let size = DVec3::new(0.2, 0.16, 0.1);
    let impact = Impact {
        damping: 2.0e5,
        damping_depth: 1.0e-6,
        ..pressure(k)
    };
    let sag = M * G / (k * size.x * size.y);
    let mut sys = rig(true, DVec3::new(0.0, 0.0, 0.5 * size.z - sag), DVec3::ZERO);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(1.0, 0.0, 0.0);
    let friction = ContactFriction {
        mu_static: mu,
        mu_dynamic: mu,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        rolling: None,
        spin: None,
    };
    sys.add_force(contact(mesh(2, block(size, [5, 4, 2])), plane(), impact, Some(friction))).unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-8),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.1, 0.005), &settings).unwrap();
    for frame in run.frames.iter().filter(|f| f.time >= 0.04) {
        close(frame.acceleration[&BodyId(2)].linear.x, -mu * G, 2.0e-3, "sliding deceleration");
    }
    let v = run.frames.last().unwrap().velocity[&BodyId(2)].linear.x;
    close(v, 1.0 - mu * G * 0.1, 2.0e-3, "speed after 0.1 s");
}

/// The data gates: an open mesh, one turned inward, a triangle naming a
/// vertex the mesh does not have, each `bad_force_element`; a mesh
/// against a point or a cam profile has no model. The document form
/// round-trips.
#[test]
fn mesh_validation_and_document_form() {
    let base = rig(true, DVec3::new(0.0, 0.0, 0.05), DVec3::ZERO);
    let (v, t) = block(DVec3::splat(0.1), [1, 1, 1]);
    let flipped: Triangles = t.iter().map(|&[a, b, c]| [a, c, b]).collect();
    let mut stray = t.clone();
    stray[0][2] = 40;
    for (bad, says) in [
        (t[2..].to_vec(), "close"),
        (flipped, "inward"),
        (stray, "does not have"),
    ] {
        let mut sys = base.clone();
        sys.add_force(contact(mesh(2, (v.clone(), bad)), plane(), pressure(1.0e7), None)).unwrap();
        let refused = dynamic_ic(&sys, 0.0).unwrap_err();
        assert_eq!(refused.code, codes::BAD_FORCE_ELEMENT);
        assert!(refused.detail.contains(says), "{refused:?}");
    }
    for other in [
        ContactGeometry::Point { marker: MarkerId(3) },
        ContactGeometry::Profile {
            marker: MarkerId(3),
            segments: vec![ProfileSegment::circle(DVec2::ZERO, 0.2)],
        },
    ] {
        let mut sys = base.clone();
        sys.add_force(contact(mesh(2, (v.clone(), t.clone())), other, pressure(1.0e7), None)).unwrap();
        assert_eq!(dynamic_ic(&sys, 0.0).unwrap_err().code, codes::CONTACT_UNSUPPORTED);
    }
    let element = contact(mesh(2, (v.clone(), t.clone())), plane(), pressure(1.0e7), None);
    let text = serde_json::to_string(&element).unwrap();
    assert_eq!(serde_json::from_str::<ForceElement>(&text).unwrap(), element, "{text}");
    let read: ContactGeometry = serde_json::from_str(
        r#"{"shape":"mesh","marker":2,"vertices":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],"triangles":[[0,2,1],[0,1,3],[0,3,2],[1,2,3]]}"#,
    )
    .unwrap();
    let ContactGeometry::Mesh { triangles, .. } = &read else {
        panic!("not a mesh");
    };
    assert_eq!(triangles.len(), 4);
    let mut sys = base.clone();
    sys.add_force(contact(read, plane(), pressure(1.0e7), None)).unwrap();
    assert!(dynamic_ic(&sys, 0.0).is_ok(), "a tetrahedron is a closed, outward mesh");
}

/// A meshed block dropped turning onto a plane, Hertzian and undamped,
/// cut coarse (one cell: its corners) and finer (4×4×2). A vertex's share
/// follows its facing (its triangles projected onto the contact normal),
/// so the law is not quite a potential: over three impacts the energy
/// moves by 6.5e-4 and 3.4e-3 of it (observed). Constant shares would
/// keep it to 2e-5, but a face pressed flat would then carry the walls'
/// triangles too. The coarse block's third impact once froze the step
/// driver: the contact events held the step at its minimum, which read
/// back from the clock a hair above it and was retried forever.
#[test]
fn a_tumbling_mesh_moves_its_energy_a_little() {
    for cells in [[1, 1, 1], [4, 4, 2]] {
        let mut sys = rig(true, DVec3::new(0.0, 0.0, 0.2), DVec3::ZERO);
        sys.bodies.get_mut(&BodyId(2)).unwrap().rotation = DQuat::from_rotation_x(0.4);
        sys.bodies.get_mut(&BodyId(2)).unwrap().angular_velocity = DVec3::new(3.0, -2.0, 5.0);
        let impact = Impact {
            exponent: 1.5,
            ..pressure(1.0e11)
        };
        sys.add_force(contact(mesh(2, block(DVec3::new(0.16, 0.12, 0.08), cells)), plane(), impact, None)).unwrap();
        let settings = HhtSettings {
            error_tol: Some(1.0e-9),
            ..HhtSettings::default()
        };
        let run = simulate(&sys, &grid(0.6, 0.01), &settings).unwrap();
        let total = |f: &DynamicFrame| energy(&sys, &f.state, &f.velocity).unwrap().total();
        let start = total(&run.frames[0]);
        let worst = run.frames.iter().map(|f| (total(f) - start).abs()).fold(0.0, f64::max);
        assert!(worst > 1.0e-4 * start && worst < 1.0e-2 * start, "{cells:?}: energy moved by {worst:e} J of {start} J");
    }
}

/// A meshed block slides on a meshed floor, pressed both ways, at the
/// Coulomb rate: its footprint crosses the floor's lattice, so its share
/// of the floor's vertices — and its normal load — ripples, but the speed
/// after 0.1 s is Coulomb's to 5e-4 (observed).
#[test]
fn a_meshed_block_slides_on_a_meshed_floor() {
    let k = 1.0e8;
    let floor = voxels([24, 24, 2], DVec3::splat(0.0125), DVec3::new(-0.15, -0.15, -0.025), |_, _, _| true);
    let mut sys = rig(true, DVec3::new(-0.05, 0.0, 0.025 - M * G / (k * 0.01)), DVec3::ZERO);
    sys.bodies.get_mut(&BodyId(2)).unwrap().velocity = DVec3::new(0.5, 0.0, 0.0);
    let friction = ContactFriction {
        mu_static: 0.3,
        mu_dynamic: 0.3,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        rolling: None,
        spin: None,
    };
    let impact = Impact {
        damping: 2.0e5,
        ..pressure(k)
    };
    sys.add_force(contact(mesh(2, block(DVec3::new(0.1, 0.1, 0.05), [8, 8, 4])), mesh(3, floor), impact, Some(friction))).unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-8),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.1, 0.005), &settings).unwrap();
    let v = run.frames.last().unwrap().velocity[&BodyId(2)].linear.x;
    close(v, 0.5 - 0.3 * G * 0.1, 2.0e-3, "speed after 0.1 s");
}

/// A plate from `z = −thickness` to `z = 0`, its top cut into the lattice
/// of `xs` × `ys` (ascending), its walls and bottom into a few large
/// triangles: a closed, outward mesh fine only where it is touched.
fn plate(xs: &[f64], ys: &[f64], thickness: f64) -> (Vec<DVec3>, Triangles) {
    let (nx, ny) = (xs.len(), ys.len());
    let mut vertices: Vec<DVec3> = Vec::with_capacity(nx * ny + 4);
    for &y in ys {
        for &x in xs {
            vertices.push(DVec3::new(x, y, 0.0));
        }
    }
    let top = |i: usize, j: usize| j * nx + i;
    let (x0, x1, y0, y1) = (xs[0], xs[nx - 1], ys[0], ys[ny - 1]);
    let base = vertices.len();
    vertices.extend([
        DVec3::new(x0, y0, -thickness),
        DVec3::new(x1, y0, -thickness),
        DVec3::new(x1, y1, -thickness),
        DVec3::new(x0, y1, -thickness),
    ]);
    let (b00, b10, b11, b01) = (base, base + 1, base + 2, base + 3);
    // Each face a convex polygon, anticlockwise seen from outside, cut
    // into a fan from its first corner.
    let mut faces: Vec<Vec<usize>> = Vec::new();
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            faces.push(vec![top(i, j), top(i + 1, j), top(i + 1, j + 1), top(i, j + 1)]);
        }
    }
    faces.push(vec![b00, b01, b11, b10]);
    faces.push([b00, b10].into_iter().chain((0..nx).rev().map(|i| top(i, 0))).collect());
    faces.push([b01].into_iter().chain((0..nx).map(|i| top(i, ny - 1))).chain([b11]).collect());
    faces.push([b00].into_iter().chain((0..ny).map(|j| top(0, j))).chain([b01]).collect());
    faces.push([b10, b11].into_iter().chain((0..ny).rev().map(|j| top(nx - 1, j))).collect());
    let triangles = faces
        .iter()
        .flat_map(|f| (1..f.len() - 1).map(move |k| [f[0], f[k], f[k + 1]]))
        .collect();
    (vertices, triangles)
}

/// A solid ball launched along a meshed floor at 1 m/s without spin
/// (μ = 0.3), the pressure undamped: it slides, spins up and rolls on at
/// `v₀/(1 + I/(m·ρ²))`, `ρ = R − δ/2` — the closed form a ball on a plane
/// rolls at, its force point the middle of the overlap — over a 2 mm
/// lattice under a contact patch 2.8 cm across. (Damped, a pressure law
/// pushes harder at the front of the patch, being pressed, than at the
/// back, being let go: rolling resistance, as a viscoelastic foundation
/// has; `tests/tier_c/README.md`.)
#[test]
fn a_ball_rolls_on_a_meshed_floor() {
    let (r, delta) = (0.05, 2.0e-3);
    let h = r - delta;
    let k = M * G / foundation(1.0, r, delta);
    let mut sys = rig(true, DVec3::new(0.0, 0.0, h), DVec3::ZERO);
    let body = sys.bodies.get_mut(&BodyId(2)).unwrap();
    body.inertia_com = DMat3::from_diagonal(DVec3::splat(0.4 * M * r * r));
    body.velocity = DVec3::new(1.0, 0.0, 0.0);
    let xs: Vec<f64> = [-0.05].into_iter().chain(even(-0.02, 0.2, 110)).chain([0.3]).collect();
    let ys: Vec<f64> = [-0.05].into_iter().chain(even(-0.016, 0.016, 16)).chain([0.05]).collect();
    let ball = ContactGeometry::Sphere {
        marker: MarkerId(2),
        radius: r,
    };
    let friction = ContactFriction {
        mu_static: 0.3,
        mu_dynamic: 0.3,
        stiction_velocity: 1.0e-4,
        friction_velocity: 1.0e-4,
        rolling: None,
        spin: None,
    };
    sys.add_force(contact(ball, mesh(3, plate(&xs, &ys, 0.05)), pressure(k), Some(friction))).unwrap();
    let settings = HhtSettings {
        error_tol: Some(1.0e-7),
        ..HhtSettings::default()
    };
    let run = simulate(&sys, &grid(0.2, 0.01), &settings).unwrap();
    let at = |t: f64| run.frames.iter().find(|f| (f.time - t).abs() < 1e-9).unwrap().state.body_pose(BodyId(2)).unwrap().0.x;
    let rolling = (at(0.2) - at(0.15)) / 0.05;
    let rho = r - 0.5 * delta;
    let expected = 1.0 / (1.0 + 0.4 * r * r / (rho * rho));
    // Observed 6.4e-4: a patch this deep (δ = 4 % of R) has its lever a
    // little off `R − δ/2`; on a 0.5 mm lattice at δ = 0.2 % it is 2e-5.
    close(rolling, expected, 2.0e-3, "rolling speed");
}
