//! Contact and impact (M5-2): penalty contact between primitive
//! geometries — the Adams `CONTACT` / `IMPACT` tier, kernel-neutral.
//!
//! This crate consumes numbers, not B-rep, so contact is offered on
//! geometries attached to markers: a point, a sphere, a capsule, a
//! cylinder, a box, a plane, a convex polyhedron (the hull of a point set),
//! a closed triangle mesh, convex or not, and a cam profile of gcs sketch
//! curves ([`crate::cam`]). B-rep contact belongs to the consumer, which
//! tessellates its geometry (a part to a mesh, or to its hull) or maps it
//! onto the primitives (a bearing ball to a sphere, a shaft to a capsule, a
//! roller or a disc to a cylinder, a table to a plane).
//!
//! **Normal force** (Adams `IMPACT`), per contact point of penetration
//! depth `d` closing at rate `ḋ`:
//!
//! ```text
//! N = max(0, k·dᵉ + c·ḋ·STEP(d, 0, 0, d_damp, 1))      d > 0
//! N = 0                                                d ≤ 0
//! ```
//!
//! The exponent `e` is the shape of the local deformation (3/2 is the
//! Hertzian sphere, 1.1–2.2 the usual engineering range); the damping is
//! ramped in over `d_damp` so the force is continuous at first touch, and
//! the whole force is clamped at zero so a contact can never pull.
//!
//! **Tangential force**: regularized Coulomb on the slip velocity in the
//! contact plane, `μ(|v_t|)·N`, with the same Stribeck curve joint
//! friction uses ([`crate::friction`]).
//!
//! **Rolling resistance and spin friction** (optional, [`FrictionCouple`]):
//! couples `lever·N` opposing the two geometries' relative angular velocity
//! in the contact plane (rolling) and about the normal (spinning) —
//! MuJoCo's rolling and torsional friction — ramped in over a transition
//! angular speed.
//!
//! **Step size.** A penalty contact is a stiff spring that switches on,
//! and the integrator pays for it in step size. Under error control it
//! also locates the switching ([`crate::integrate`], "Contact events"):
//! contacts begin and end on step boundaries to the error tolerance, and
//! no step carries a part through a thin one. On a bouncing ball with
//! `k = 1e8 N/m^1.5` the worst energy error over three bounces is 2.2e-3
//! of the drop energy at the default error tolerance (1e-6), 2.8e-4 at
//! 1e-8 and 1.8e-5 at 1e-10 — the step size, not the numerical damping,
//! is what matters. Tighten [`crate::HhtSettings::error_tol`] for impact
//! work, and prefer the softest stiffness the application can live with.
//!
//! **Contact points.** Every pair but two planes is modelled, and each
//! element resolves to a fixed number of candidate points: a sphere or
//! point against anything gives one, a capsule against a plane two (its
//! end spheres — a capsule lying flat rests on both, a tilted one loads
//! the lower end only), a box against a plane its eight corners, two swept
//! shapes the closest pair, a sphere or point against a box the box's
//! closest point — on a face, an edge or a corner (from inside, through
//! the nearest face) — and a capsule against a box three: its end spheres
//! and its axis's deepest point, which carries only the penetration beyond
//! the ends. For all of these an index means the same feature from frame
//! to frame. A box against a box gives eight slots: the corners of the
//! other box's face clipped against the reference face of the
//! separating-axis test, or one point between two crossed edges — the
//! slots follow the clipped polygon, not a feature. Those corners carry
//! their share of the overlap's area (`ContactLoad::share`: a full
//! face's four corners 1 each, as a box on a plane), so the face contact's
//! stiffness follows the overlap continuously instead of jumping with the
//! number of corners. A convex polyhedron rests on a plane on its corners
//! (a slot each), meets a point, a sphere or a capsule as a box does, and
//! a box or another polyhedron as two boxes do: the separating-axis test
//! between convex polyhedra, its slots as many as the two widest faces
//! have corners (`convex`). A cylinder rests on a plane on eight slots,
//! four on each end's rim (the deepest point and one each quarter turn on:
//! standing, it rests on its lower end's four, as a box face on its
//! corners; lying, on the deepest point of each rim), meets a point, a
//! sphere or a capsule as a box does, and a box, a polyhedron or another
//! cylinder by the separating-axis test on its own reach, no facets: an end
//! on a face is its square clipped to the face, its side on a face the
//! side's line clipped to the face (its two ends), an edge or another
//! side across its side one point, a rim on an edge or a rim one point
//! (`cylinder`). A mesh gives one slot per vertex — two
//! meshes, both sets — each pressed out of the other geometry under a
//! pressure law over the vertex's area (`mesh`). A cam profile against a
//! point, a sphere or a plane gives one slot per segment and one per
//! corner, and against a cylinder (a roller along the profile's Z) as many
//! at each of its ends, each end's circle meeting the outline as a ball's
//! disc does. Each carries force in
//! its own region, so a tangent join hands the contact on without
//! counting it twice ([`crate::cam`]). A candidate with no penetration
//! carries no force.
//! Two planes are refused: two half-spaces overlap without bound unless
//! they are parallel, so there is no penetration to push back (MuJoCo has
//! no plane-plane pair either); a flat part with an extent is a
//! [`ContactGeometry::Box`].

use glam::{DVec2, DVec3};
use serde::{Deserialize, Serialize};

use crate::body::MarkerId;
use crate::cam::{Map2, Outline, ProfileSegment, Touch};
use crate::dynamics::point_force;
use crate::error::{codes, MbdError};
use crate::force::{ForceElement, ForceId};
use crate::friction::{check_curve, smooth_step, stribeck, SLIP_EPS};
use crate::kinematics::{read_pose, Problem, Twist};

mod convex;
mod cylinder;
mod mesh;

use convex::{Hull, Posed};
use cylinder::Cylinder;
use mesh::{Mesh, PosedMesh};

/// Below this distance two swept shapes have no line of action.
const CENTER_EPS: f64 = 1.0e-12;

/// What counts as the same signed distance along a segment (relative to
/// its length): the flat bottom of a segment parallel to a face.
const FLAT_TOL: f64 = 1.0e-12;

/// The contact points of a box against a box: the clipped face has at most
/// eight corners.
const BOX_SLOTS: usize = 8;

/// An edge-pair axis is taken over a face axis only when its overlap is
/// clearly smaller (ODE's bias): face contact is the stable reading of a
/// near tie.
const EDGE_BIAS: f64 = 0.95;

/// A contact primitive, placed by a marker.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "shape", rename_all = "snake_case")]
pub enum ContactGeometry {
    /// The marker's origin, with no extent.
    Point { marker: MarkerId },
    /// A sphere centred at the marker's origin.
    Sphere { marker: MarkerId, radius: f64 },
    /// A capsule along the marker's Z axis: the segment from `−half_length`
    /// to `+half_length` swept by `radius`.
    Capsule {
        marker: MarkerId,
        radius: f64,
        half_length: f64,
    },
    /// A cylinder along the marker's Z axis, flat at its ends: the disc of
    /// `radius` swept from `−half_length` to `+half_length`. Exact against
    /// every geometry: an end is a face of four (four rim points, as a box
    /// face's corners), the side touches along a line (its two ends) and a
    /// rim at a point; on a cam profile it is a roller, its axis along the
    /// profile's Z, each end's circle on the outline (`cylinder` in the
    /// module notes).
    Cylinder {
        marker: MarkerId,
        radius: f64,
        half_length: f64,
    },
    /// A box centred at the marker's origin, with half-extents along the
    /// marker's axes. Against a plane its corners touch; against a point, a
    /// sphere or a capsule, its faces, edges and corners; against a box,
    /// its faces and edges by the separating-axis test.
    Box {
        marker: MarkerId,
        half_extents: DVec3,
    },
    /// A convex polyhedron: the convex hull of `vertices`, in the marker's
    /// frame — a mesh's vertices, its hull being what touches, as mesh
    /// contact is in MuJoCo and Simscape Multibody; a part with a hollow
    /// or a re-entrant corner is several. At least four points not in one
    /// plane; points inside the hull, or on it but no corner, are passed
    /// over. It touches every geometry but a cam profile: a plane on its
    /// corners; a point, a sphere or a capsule as a box does; a box or
    /// another convex polyhedron by the separating-axis test, as two boxes
    /// (`convex` in the module notes).
    Convex {
        marker: MarkerId,
        vertices: Vec<DVec3>,
    },
    /// A closed triangle mesh, convex or not, in the marker's frame: each
    /// triangle three indices into `vertices`, anticlockwise seen from
    /// outside, every edge shared by two triangles. It touches through its
    /// vertices (node contact, as RecurDyn's and MotionSolve's node mode):
    /// each vertex pressed out of the other geometry, or two meshes each
    /// other's both ways, so a mesh must be finer than the patches it
    /// touches with. **The law is a pressure** here: [`Impact`]'s stiffness
    /// and damping per unit area (N/m² per mᵉ, N·s/m³), each vertex
    /// carrying its area facing the contact (`mesh` in the module notes).
    /// It touches every geometry but a point (which encloses no area: give
    /// it a radius) and a cam profile.
    Mesh {
        marker: MarkerId,
        vertices: Vec<DVec3>,
        triangles: Vec<[usize; 3]>,
    },
    /// The marker's XY plane, material on the `−Z` side: `+Z` is the
    /// outward normal.
    Plane { marker: MarkerId },
    /// A cam profile ([`crate::cam`]): a closed outline of gcs sketch
    /// curves (lines, arcs, ellipse arcs, splines and offsets, or one closed
    /// curve: a circle, an ellipse, a closed spline) in the marker's XY plane,
    /// extruded along its Z without end, material inside. It touches a
    /// point or a sphere (knife-edge and roller followers), a plane (a
    /// flat-faced follower, its normal taken in the profile's plane) and
    /// another profile in a parallel plane (a profiled follower, a Geneva
    /// wheel's pin, a ratchet's pawl, a gear's teeth; [`crate::cam`]). Two
    /// profiles touch at the height midway between their markers, in a
    /// planar mechanism: their markers' Z axes parallel or opposite
    /// (within [`PARALLEL`]).
    Profile {
        marker: MarkerId,
        segments: Vec<ProfileSegment>,
    },
}

impl ContactGeometry {
    pub fn marker(&self) -> MarkerId {
        match self {
            ContactGeometry::Point { marker }
            | ContactGeometry::Sphere { marker, .. }
            | ContactGeometry::Capsule { marker, .. }
            | ContactGeometry::Cylinder { marker, .. }
            | ContactGeometry::Box { marker, .. }
            | ContactGeometry::Convex { marker, .. }
            | ContactGeometry::Mesh { marker, .. }
            | ContactGeometry::Plane { marker }
            | ContactGeometry::Profile { marker, .. } => *marker,
        }
    }

    /// Whether the numbers are usable.
    pub(crate) fn check(&self) -> Result<(), &'static str> {
        match self {
            ContactGeometry::Profile { segments, .. } => return Outline::new(segments).map(|_| ()),
            ContactGeometry::Convex { vertices, .. } => return Hull::shared(vertices).map(|_| ()),
            ContactGeometry::Mesh {
                vertices, triangles, ..
            } => return Mesh::shared(vertices, triangles).map(|_| ()),
            _ => {}
        }
        let ok = match self {
            ContactGeometry::Point { .. } | ContactGeometry::Plane { .. } => true,
            ContactGeometry::Sphere { radius, .. } => radius.is_finite() && *radius > 0.0,
            ContactGeometry::Capsule {
                radius,
                half_length,
                ..
            }
            | ContactGeometry::Cylinder {
                radius,
                half_length,
                ..
            } => {
                radius.is_finite() && *radius > 0.0 && half_length.is_finite() && *half_length > 0.0
            }
            ContactGeometry::Box { half_extents, .. } => {
                half_extents.is_finite() && half_extents.min_element() > 0.0
            }
            ContactGeometry::Convex { .. } | ContactGeometry::Mesh { .. } | ContactGeometry::Profile { .. } => true,
        };
        ok.then_some(())
            .ok_or("contact geometry needs finite positive dimensions")
    }

    /// The shape the solver sees it as ([`Placed`]).
    fn class(&self) -> Class {
        match self {
            ContactGeometry::Point { .. }
            | ContactGeometry::Sphere { .. }
            | ContactGeometry::Capsule { .. } => Class::Swept,
            ContactGeometry::Box { .. } => Class::Box,
            ContactGeometry::Cylinder { .. } => Class::Cylinder,
            ContactGeometry::Convex { .. } => Class::Convex,
            ContactGeometry::Mesh { .. } => Class::Mesh,
            ContactGeometry::Plane { .. } => Class::Plane,
            ContactGeometry::Profile { .. } => Class::Profile,
        }
    }
}

/// The shapes of [`Placed`], before placement: what decides whether a
/// pair has a contact model.
#[derive(Clone, Copy)]
enum Class {
    Swept,
    Plane,
    Box,
    Cylinder,
    Convex,
    Mesh,
    Profile,
}

/// The normal force law of a contact (Adams `IMPACT`), and of a joint's
/// end stops ([`crate::ForceElement::JointLimit`], Adams `BISTOP`), whose
/// penetration is the joint coordinate's overshoot. The units below are a
/// contact's and a stop on a translation's; a stop on a rotation reads
/// them per radian (N·m/radᵉ, N·m·s/rad, rad), and a contact with a mesh
/// ([`ContactGeometry::Mesh`]) per unit area — a pressure (N/m² per mᵉ,
/// N·s/m³).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Impact {
    /// Stiffness (N/mᵉ).
    pub stiffness: f64,
    /// Force exponent: `3/2` for Hertzian spheres, `1.1`–`2.2` in
    /// engineering practice (Adams' default is `2.2`).
    pub exponent: f64,
    /// Full damping coefficient (N·s/m).
    pub damping: f64,
    /// Penetration at which the damping reaches its full value (m): the
    /// `STEP` ramp that keeps the force continuous at first touch.
    pub damping_depth: f64,
}

impl Default for Impact {
    /// The Adams `IMPACT` defaults, in SI.
    fn default() -> Self {
        Self {
            stiffness: 1.0e5,
            exponent: 2.2,
            damping: 10.0,
            damping_depth: 1.0e-4,
        }
    }
}

impl Impact {
    /// A linear end stop (`e = 1`) sized from what it holds: against
    /// `inertia` (the mass a slide moves, kg, or the moment of inertia
    /// about a hinge's axis, kg·m²) it rings at `frequency_hz` undamped,
    /// `k = I·ω²`, and at the damping ratio `damping_ratio`,
    /// `c = 2ζ·I·ω`; the damping ramps in over a micrometre (or
    /// microradian). A stop some ten times faster than the motion it ends
    /// reads as rigid without making the integrator crawl; `ζ` between 0.1
    /// and 0.5 takes up most of the impact (the restitution is about
    /// `exp(−ζπ/√(1 − ζ²))`, a little above it as the force lets go at
    /// zero). A non-positive inertia or frequency gives a law that
    /// [`crate::System::validate`] refuses.
    pub fn linear_stop(inertia: f64, frequency_hz: f64, damping_ratio: f64) -> Self {
        let omega = std::f64::consts::TAU * frequency_hz;
        Self {
            stiffness: inertia * omega * omega,
            exponent: 1.0,
            damping: 2.0 * damping_ratio * inertia * omega,
            damping_depth: 1.0e-6,
        }
    }

    pub(crate) fn check(&self) -> Result<(), &'static str> {
        if ![
            self.stiffness,
            self.exponent,
            self.damping,
            self.damping_depth,
        ]
        .iter()
        .all(|v| v.is_finite())
        {
            return Err("non-finite impact parameters");
        }
        if self.stiffness <= 0.0 || self.exponent < 1.0 {
            return Err("an impact law needs a positive stiffness and an exponent of at least 1");
        }
        if self.damping < 0.0 || self.damping_depth <= 0.0 {
            return Err("an impact law needs damping ≥ 0 over a positive damping depth");
        }
        Ok(())
    }

    /// `k·dᵉ + c·ḋ·STEP(d)`, clamped at zero: a contact pushes, never
    /// pulls. `depth ≤ 0` is no contact.
    pub(crate) fn force(&self, depth: f64, closing: f64) -> f64 {
        if depth <= 0.0 {
            return 0.0;
        }
        let ramp = smooth_step(depth / self.damping_depth);
        (self.stiffness * depth.powf(self.exponent) + self.damping * ramp * closing).max(0.0)
    }

    /// The elastic energy stored at penetration `depth`:
    /// `k·d^(e+1)/(e+1)` (the damping is not a potential).
    pub(crate) fn energy(&self, depth: f64) -> f64 {
        if depth <= 0.0 {
            return 0.0;
        }
        self.stiffness * depth.powf(self.exponent + 1.0) / (self.exponent + 1.0)
    }
}

/// Regularized Coulomb friction in the contact plane.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ContactFriction {
    pub mu_static: f64,
    pub mu_dynamic: f64,
    /// Slip at which the coefficient reaches `mu_static` (m/s).
    pub stiction_velocity: f64,
    /// Slip at and beyond which it is `mu_dynamic` (m/s).
    pub friction_velocity: f64,
    /// Rolling resistance, if any: a couple against the relative angular
    /// velocity in the contact plane.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rolling: Option<FrictionCouple>,
    /// Spin (torsional) friction, if any: a couple against the relative
    /// angular velocity about the contact normal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spin: Option<FrictionCouple>,
}

/// A friction couple `lever·N` resisting a relative rotation of the two
/// geometries, on the first geometry and equal and opposite on the second.
/// As rolling resistance, the deformation of a rolling contact moves the
/// normal force ahead of the contact point by `lever` — the rolling
/// resistance coefficient times the rolling radius; as spin friction,
/// `lever` is the friction coefficient times the effective radius of the
/// contact patch (MuJoCo's rolling and torsional friction coefficients).
/// Like the sliding friction it is regularized: the couple ramps in
/// (`STEP`) up to the relative angular speed `transition`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FrictionCouple {
    /// The lever (m).
    pub lever: f64,
    /// The relative angular speed at which the couple is full (rad/s).
    pub transition: f64,
}

impl FrictionCouple {
    fn check(&self) -> Result<(), &'static str> {
        if !(self.lever.is_finite() && self.lever >= 0.0) {
            return Err("a friction couple needs a finite lever ≥ 0");
        }
        if !(self.transition.is_finite() && self.transition > 0.0) {
            return Err("a friction couple needs a positive transition speed");
        }
        Ok(())
    }

    /// The couple against the relative angular velocity `w` at normal
    /// force `normal_force`.
    fn against(&self, w: DVec3, normal_force: f64) -> DVec3 {
        let speed = w.length();
        if speed > SLIP_EPS {
            -self.lever * normal_force * smooth_step(speed / self.transition) * w / speed
        } else {
            DVec3::ZERO
        }
    }
}

impl ContactFriction {
    fn check(&self) -> Result<(), &'static str> {
        check_curve(
            self.mu_static,
            self.mu_dynamic,
            self.stiction_velocity,
            self.friction_velocity,
        )?;
        for couple in [self.rolling, self.spin].into_iter().flatten() {
            couple.check()?;
        }
        Ok(())
    }

    fn coefficient(&self, slip: f64) -> f64 {
        stribeck(
            self.mu_static,
            self.mu_dynamic,
            self.stiction_velocity,
            self.friction_velocity,
            slip,
        )
    }
}

/// One contact point's load at an instant — what the commercial tools plot
/// per contact.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ContactLoad {
    /// The contact element.
    pub force_element: ForceId,
    /// Which candidate point of that element (the same feature from frame
    /// to frame — a capsule against a plane is `0` and `1`, a box's
    /// corners `0..8` — except a box against a box, whose eight slots
    /// follow its clipped contact polygon).
    pub index: usize,
    /// Where the force acts (world).
    pub point: DVec3,
    /// Unit normal, the direction the contact pushes the *first* geometry.
    pub normal: DVec3,
    /// Penetration (m); `≤ 0` is separation, and then nothing acts.
    pub depth: f64,
    /// Closing speed along the normal (m/s; positive = penetrating).
    pub closing: f64,
    /// Normal force (N, never negative).
    pub normal_force: f64,
    /// Tangential slip speed in the contact plane (m/s).
    pub slip: f64,
    /// Friction force on the first geometry (N, world).
    pub friction_force: DVec3,
    /// Rolling-resistance couple on the first geometry (N·m, world); the
    /// second takes the opposite.
    #[serde(default)]
    pub rolling_torque: DVec3,
    /// Spin-friction couple on the first geometry (N·m, world, along the
    /// normal); the second takes the opposite.
    #[serde(default)]
    pub spin_torque: DVec3,
    /// The torque this point's load puts on the first geometry about its
    /// marker's origin (N·m, world): the moment of the normal and friction
    /// force plus the two couples — summed over an element, the contact's
    /// torque in the reaction convention (about marker I's origin).
    #[serde(default)]
    pub torque: DVec3,
    /// The share of the contact this point carries, scaling its penalty
    /// force and stored energy: `1`, except two boxes or convex polyhedra
    /// face to face, whose clipped face's corners carry their part of its
    /// area in units of a corner's part of a full face — of the two faces,
    /// the one with less area per corner. A full face's corners carry `1`
    /// each, as on a plane. A mesh's vertex carries its area (m²) facing
    /// the contact — a third of each triangle at it, projected onto the
    /// contact normal, half of it between two meshes — the law being a
    /// pressure there; 0 apart.
    #[serde(default = "one")]
    pub share: f64,
}

fn one() -> f64 {
    1.0
}

/// A geometry placed in the world: the solver's shapes.
enum Placed {
    /// `a`..`b` swept by `radius` (`a == b` is a sphere, `radius == 0` a
    /// point).
    Swept { a: DVec3, b: DVec3, radius: f64 },
    /// A plane through `p` with outward unit normal `n`.
    Plane { p: DVec3, n: DVec3 },
    /// A box: its centre, axes and half-extents.
    Box {
        center: DVec3,
        axes: [DVec3; 3],
        half: DVec3,
    },
    /// A cylinder.
    Cylinder(Cylinder),
    /// A convex polyhedron.
    Convex(Posed),
    /// A closed triangle mesh.
    Mesh(PosedMesh),
    /// A cam profile: the outline in the plane through `origin` spanned by
    /// `axes[0]` and `axes[1]`, extruded along `axes[2]`.
    Profile {
        origin: DVec3,
        axes: [DVec3; 3],
        outline: std::rc::Rc<Outline>,
    },
}

/// A box's eight corners, in a fixed order (bit `k` of the index picks
/// the side along axis `k`).
fn corners(center: DVec3, axes: &[DVec3; 3], half: DVec3) -> [DVec3; 8] {
    let (ex, ey, ez) = (half.x * axes[0], half.y * axes[1], half.z * axes[2]);
    let mut corners = [DVec3::ZERO; 8];
    for (k, corner) in corners.iter_mut().enumerate() {
        let sign = |bit: usize| if k & (1 << bit) == 0 { -1.0 } else { 1.0 };
        *corner = center + sign(0) * ex + sign(1) * ey + sign(2) * ez;
    }
    corners
}

/// One candidate contact point.
struct Candidate {
    /// Where the force acts (the middle of the overlap).
    point: DVec3,
    /// Unit normal, pointing the way the contact pushes the first shape.
    normal: DVec3,
    /// Penetration depth (positive when overlapping).
    depth: f64,
    /// The share of the contact this point carries (see
    /// [`ContactLoad::share`]).
    share: f64,
    /// Geometric penetration not in `depth`: 0, except a capsule's
    /// deepest point on a box, whose `depth` is only what lies beyond its
    /// ends. The contact-event control watches `depth + beyond`.
    beyond: f64,
}

/// Place a geometry in the world at `params`.
fn place(problem: &Problem, params: &[f64], vel: &[Twist], g: &ContactGeometry) -> Placed {
    let frame = problem.frame(params, vel, g.marker());
    let (p, x, y, z) = (frame.p.v, frame.x.v, frame.y.v, frame.z.v);
    match g {
        ContactGeometry::Point { .. } => Placed::Swept {
            a: p,
            b: p,
            radius: 0.0,
        },
        ContactGeometry::Sphere { radius, .. } => Placed::Swept {
            a: p,
            b: p,
            radius: *radius,
        },
        ContactGeometry::Capsule {
            radius,
            half_length,
            ..
        } => Placed::Swept {
            a: p - *half_length * z,
            b: p + *half_length * z,
            radius: *radius,
        },
        ContactGeometry::Box { half_extents, .. } => Placed::Box {
            center: p,
            axes: [x, y, z],
            half: *half_extents,
        },
        ContactGeometry::Cylinder {
            radius,
            half_length,
            ..
        } => Placed::Cylinder(Cylinder {
            center: p,
            axes: [x, y, z],
            radius: *radius,
            half: *half_length,
        }),
        ContactGeometry::Convex { vertices, .. } => Placed::Convex(Posed::new(
            Hull::shared(vertices).expect("validated convex geometry"),
            p,
            &[x, y, z],
        )),
        ContactGeometry::Mesh {
            vertices, triangles, ..
        } => Placed::Mesh(PosedMesh::new(
            Mesh::shared(vertices, triangles).expect("validated mesh"),
            p,
            [x, y, z],
        )),
        ContactGeometry::Plane { .. } => Placed::Plane { p, n: z },
        ContactGeometry::Profile { segments, .. } => Placed::Profile {
            origin: p,
            axes: [x, y, z],
            outline: Outline::shared(segments).expect("validated profile"),
        },
    }
}

/// A point in a profile's plane: its coordinates there and its height
/// along the extrusion.
fn in_profile(origin: DVec3, axes: &[DVec3; 3], world: DVec3) -> (DVec2, f64) {
    let d = world - origin;
    (DVec2::new(d.dot(axes[0]), d.dot(axes[1])), d.dot(axes[2]))
}

/// A profile candidate in the world, at height `w` along the extrusion:
/// its force point in the middle of the overlap, `toward` the side the
/// other shape's overlap lies on.
fn profile_candidate(origin: DVec3, axes: &[DVec3; 3], w: f64, touch: &Touch, toward: f64) -> Candidate {
    let world = |v: DVec2| v.x * axes[0] + v.y * axes[1];
    let normal = world(touch.normal);
    let at = origin + world(touch.point) + w * axes[2];
    Candidate {
        point: at + toward * 0.5 * touch.depth.max(0.0) * normal,
        normal,
        depth: touch.depth,
        share: touch.share,
        beyond: 0.0,
    }
}

/// A sphere of `radius` at `center` against a plane: penetration along the
/// plane's normal, the force point in the middle of the overlap.
fn sphere_plane(center: DVec3, radius: f64, p: DVec3, n: DVec3) -> Candidate {
    let height = (center - p).dot(n);
    let depth = radius - height;
    Candidate {
        point: center - n * (radius - 0.5 * depth.max(0.0)),
        normal: n,
        depth,
        share: 1.0,
        beyond: 0.0,
    }
}

/// A sphere of `radius` at `center` against a box: the box point closest
/// to the centre (the centre clamped into the box, in its axes) and the
/// normal from it to the centre; a centre inside the box leaves through
/// the nearest face. The force point is the middle of the overlap.
fn sphere_box(center: DVec3, radius: f64, box_center: DVec3, axes: &[DVec3; 3], half: DVec3) -> Candidate {
    let d = center - box_center;
    let local = DVec3::new(d.dot(axes[0]), d.dot(axes[1]), d.dot(axes[2]));
    let clamped = local.clamp(-half, half);
    let (surface, normal, depth) = if clamped != local {
        let surface = box_center + clamped.x * axes[0] + clamped.y * axes[1] + clamped.z * axes[2];
        let gap = center - surface;
        let distance = gap.length();
        (surface, gap / distance, radius - distance)
    } else {
        // Inside: out through the face nearest the centre.
        let inside = half - local.abs();
        let k = if inside.x <= inside.y && inside.x <= inside.z {
            0
        } else if inside.y <= inside.z {
            1
        } else {
            2
        };
        let normal = axes[k] * if local[k] < 0.0 { -1.0 } else { 1.0 };
        (center + normal * inside[k], normal, radius + inside[k])
    };
    Candidate {
        point: 0.5 * ((center - normal * radius) + surface),
        normal,
        depth,
        share: 1.0,
        beyond: 0.0,
    }
}

/// The signed distance from `x` to a box: the distance outside, minus the
/// distance to the nearest face inside (convex in `x`).
fn box_distance(x: DVec3, center: DVec3, axes: &[DVec3; 3], half: DVec3) -> f64 {
    let d = x - center;
    let q = DVec3::new(d.dot(axes[0]), d.dot(axes[1]), d.dot(axes[2])).abs() - half;
    q.max(DVec3::ZERO).length() + q.max_element().min(0.0)
}

/// The parameter in `[0, 1]` of the point of segment `a`..`b` deepest in a
/// box (smallest signed distance, a convex function of the parameter),
/// exactly. In the box's axes the segment's coordinates are linear, and
/// the signed distance is smooth between the parameters where a coordinate
/// crosses zero or a face plane or two faces' slacks are equal: outside it
/// is the root of a quadratic per piece, inside the largest of linear
/// slacks. So its minimum lies at one of those parameters or at a piece's
/// quadratic vertex — a few dozen evaluations. Of a flat minimum (a
/// segment parallel to a face) the middle, so the answer is deterministic.
fn deepest_on_segment(a: DVec3, b: DVec3, center: DVec3, axes: &[DVec3; 3], half: DVec3) -> f64 {
    let (pa, dir) = (a - center, b - a);
    let p = [pa.dot(axes[0]), pa.dot(axes[1]), pa.dot(axes[2])];
    let d = [dir.dot(axes[0]), dir.dot(axes[1]), dir.dot(axes[2])];
    let h = [half.x, half.y, half.z];
    let mut breaks = [0.0_f64; 24];
    let mut nb = 0;
    let push = |t: f64, list: &mut [f64; 24], n: &mut usize| {
        if t > 0.0 && t < 1.0 {
            list[*n] = t;
            *n += 1;
        }
    };
    breaks[0] = 0.0;
    breaks[1] = 1.0;
    nb += 2;
    for k in 0..3 {
        if d[k] != 0.0 {
            for target in [-h[k], 0.0, h[k]] {
                push((target - p[k]) / d[k], &mut breaks, &mut nb);
            }
        }
    }
    for i in 0..3 {
        for j in i + 1..3 {
            for si in [-1.0, 1.0] {
                for sj in [-1.0, 1.0] {
                    // si·l_i − h_i = sj·l_j − h_j
                    let den = si * d[i] - sj * d[j];
                    if den != 0.0 {
                        push((h[i] - h[j] - si * p[i] + sj * p[j]) / den, &mut breaks, &mut nb);
                    }
                }
            }
        }
    }
    let breaks = &mut breaks[..nb];
    breaks.sort_unstable_by(f64::total_cmp);
    // The vertex of each piece's squared outside distance.
    let mut vertices = [0.0_f64; 24];
    let mut nv = 0;
    for w in breaks.windows(2) {
        let (t0, t1) = (w[0], w[1]);
        if t1 <= t0 {
            continue;
        }
        let mid = 0.5 * (t0 + t1);
        let (mut quad, mut lin) = (0.0, 0.0);
        for k in 0..3 {
            let l = p[k] + mid * d[k];
            if l.abs() > h[k] {
                // (s·(p + t·d) − h)²
                let s = l.signum();
                quad += d[k] * d[k];
                lin += 2.0 * s * d[k] * (s * p[k] - h[k]);
            }
        }
        if quad > 0.0 {
            let t = -lin / (2.0 * quad);
            if t > t0 && t < t1 {
                vertices[nv] = t;
                nv += 1;
            }
        }
    }
    let f = |t: f64| box_distance(a + t * dir, center, axes, half);
    let candidates = || breaks.iter().chain(&vertices[..nv]).copied();
    let best = candidates().map(f).fold(f64::INFINITY, f64::min);
    // The flat bottom: where f stays within rounding of its minimum.
    let floor = best + FLAT_TOL * (1.0 + dir.length());
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for t in candidates().filter(|&t| f(t) <= floor) {
        lo = lo.min(t);
        hi = hi.max(t);
    }
    0.5 * (lo + hi)
}

/// A capsule (`a`..`b` swept by `radius`) against a box: its two end
/// spheres, and the segment's point deepest in the box carrying the
/// penetration beyond both ends. A capsule lying on a face rests on its
/// ends (the deepest point is no deeper); one lying across an edge or a
/// ridge rests on the point that crosses it; the load passes continuously
/// between them.
fn capsule_box(a: DVec3, b: DVec3, radius: f64, center: DVec3, axes: &[DVec3; 3], half: DVec3) -> Vec<Candidate> {
    let ends = [
        sphere_box(a, radius, center, axes, half),
        sphere_box(b, radius, center, axes, half),
    ];
    let t = deepest_on_segment(a, b, center, axes, half);
    let mut middle = sphere_box(a + t * (b - a), radius, center, axes, half);
    middle.beyond = ends[0].depth.max(ends[1].depth).max(0.0);
    middle.depth -= middle.beyond;
    let [first, second] = ends;
    vec![first, second, middle]
}

/// A placed box: centre, unit axes, half-extents.
#[derive(Clone, Copy)]
struct Cuboid {
    center: DVec3,
    axes: [DVec3; 3],
    half: DVec3,
}

impl Cuboid {
    /// The point `Σ ±half·axis` on the side `toward` points to, but along
    /// `skip` (the edge's direction): the middle of the edge parallel to
    /// `skip` nearest `toward`.
    fn edge_middle(&self, skip: usize, toward: DVec3) -> DVec3 {
        let mut p = self.center;
        for k in (0..3).filter(|&k| k != skip) {
            let side = if self.axes[k].dot(toward) >= 0.0 { 1.0 } else { -1.0 };
            p += side * self.half[k] * self.axes[k];
        }
        p
    }
}

/// A convex polygon of at most [`BOX_SLOTS`] corners: a box face clipped
/// by four planes (each cut adds at most one corner).
#[derive(Clone, Copy)]
struct Polygon {
    corners: [DVec3; BOX_SLOTS],
    len: usize,
}

impl Polygon {
    fn corners(&self) -> &[DVec3] {
        &self.corners[..self.len]
    }

    /// The part on the side `x·normal ≤ offset` (Sutherland–Hodgman).
    fn clip(&self, normal: DVec3, offset: f64) -> Polygon {
        let mut out = Polygon {
            corners: [DVec3::ZERO; BOX_SLOTS],
            len: 0,
        };
        let mut keep = |v: DVec3| {
            if out.len < BOX_SLOTS {
                out.corners[out.len] = v;
                out.len += 1;
            }
        };
        let poly = self.corners();
        for (k, &p) in poly.iter().enumerate() {
            let q = poly[(k + 1) % poly.len()];
            let (dp, dq) = (p.dot(normal) - offset, q.dot(normal) - offset);
            if dp <= 0.0 {
                keep(p);
            }
            if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
                keep(p + (q - p) * (dp / (dp - dq)));
            }
        }
        out
    }
}

/// A box (`first`) against a box (`second`): the separating-axis test
/// over the fifteen axes (each box's three face normals, the nine edge
/// pairs) picks the axis of least overlap — the contact normal, from the
/// second box toward the first. On a face axis the other box's most
/// opposed face is clipped against the reference face's sides, each corner
/// of the clipped polygon (at most eight) penetrating by its depth below
/// the reference face; on an edge-pair axis, one point between the two
/// edges' closest points, at the overlap. Always [`BOX_SLOTS`] candidates
/// (the unused ones carry nothing): the slots follow the clipped polygon,
/// not a feature, so a slot's point may move between frames.
fn box_box(a: &Cuboid, b: &Cuboid) -> Vec<Candidate> {
    #[derive(Clone, Copy)]
    enum Axis {
        FaceA(usize),
        FaceB(usize),
        Edge(usize, usize),
    }
    let t = a.center - b.center;
    // The direction cosines r[i][j] = aᵢ·bⱼ and the offset in either box's
    // axes: every axis's overlap from them (no vector per axis).
    let r: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| a.axes[i].dot(b.axes[j])));
    let ra: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| r[i][j].abs()));
    let ta: [f64; 3] = std::array::from_fn(|i| t.dot(a.axes[i]));
    let tb: [f64; 3] = std::array::from_fn(|j| t.dot(b.axes[j]));
    let (ha, hb) = (a.half, b.half);
    let mut face = (f64::INFINITY, Axis::FaceA(0));
    for i in 0..3 {
        let o = ha[i] + (0..3).map(|j| hb[j] * ra[i][j]).sum::<f64>() - ta[i].abs();
        if o < face.0 {
            face = (o, Axis::FaceA(i));
        }
    }
    for j in 0..3 {
        let o = (0..3).map(|i| ha[i] * ra[i][j]).sum::<f64>() + hb[j] - tb[j].abs();
        if o < face.0 {
            face = (o, Axis::FaceB(j));
        }
    }
    let mut edge = (f64::INFINITY, Axis::Edge(0, 0));
    for i in 0..3 {
        let (i1, i2) = ((i + 1) % 3, (i + 2) % 3);
        for j in 0..3 {
            let (j1, j2) = ((j + 1) % 3, (j + 2) % 3);
            // |aᵢ × bⱼ| = √(1 − rᵢⱼ²); parallel edges have a face axis already.
            let length = (1.0 - r[i][j] * r[i][j]).max(0.0).sqrt();
            if length < 1.0e-6 {
                continue;
            }
            let reach = ha[i1] * ra[i2][j] + ha[i2] * ra[i1][j] + hb[j1] * ra[i][j2] + hb[j2] * ra[i][j1];
            let offset = (ta[i2] * r[i1][j] - ta[i1] * r[i2][j]).abs();
            let o = (reach - offset) / length;
            if o < edge.0 {
                edge = (o, Axis::Edge(i, j));
            }
        }
    }
    let (depth, axis) = if edge.0 < EDGE_BIAS * face.0 { edge } else { face };
    let l = match axis {
        Axis::FaceA(i) => a.axes[i],
        Axis::FaceB(j) => b.axes[j],
        Axis::Edge(i, j) => a.axes[i].cross(b.axes[j]).normalize(),
    };
    // From the second box toward the first.
    let n = if t.dot(l) < 0.0 { -l } else { l };
    let pad = |point: DVec3, depth: f64| Candidate {
        point,
        normal: n,
        depth,
        share: 1.0,
        beyond: 0.0,
    };
    let mut out = Vec::with_capacity(BOX_SLOTS);
    if depth < 0.0 {
        // Apart along this axis: nothing touches.
        out.resize_with(BOX_SLOTS, || pad(0.5 * (a.center + b.center), depth));
        return out;
    }
    match axis {
        Axis::Edge(i, j) => {
            let (pa, pb) = (a.edge_middle(i, -n), b.edge_middle(j, n));
            let (ea, eb) = (a.half[i] * a.axes[i], b.half[j] * b.axes[j]);
            let (s, u) = closest_parameters(pa - ea, pa + ea, pb - eb, pb + eb);
            let ca = pa - ea + s * 2.0 * ea;
            let cb = pb - eb + u * 2.0 * eb;
            out.push(pad(0.5 * (ca + cb), depth));
        }
        Axis::FaceA(k) | Axis::FaceB(k) => {
            // The reference face, facing the other (incident) box.
            let (reference, incident, facing) = match axis {
                Axis::FaceA(_) => (a, b, -n),
                _ => (b, a, n),
            };
            let face_center = reference.center + facing * reference.half[k];
            let m = (0..3)
                .max_by(|&x, &y| {
                    let dot = |q: usize| incident.axes[q].dot(facing).abs();
                    dot(x).total_cmp(&dot(y))
                })
                .expect("three axes");
            let toward = if incident.axes[m].dot(facing) > 0.0 { -1.0 } else { 1.0 };
            let inc_center = incident.center + toward * incident.half[m] * incident.axes[m];
            let (p, q) = ((m + 1) % 3, (m + 2) % 3);
            let (ep, eq) = (incident.half[p] * incident.axes[p], incident.half[q] * incident.axes[q]);
            let mut face = Polygon {
                corners: [DVec3::ZERO; BOX_SLOTS],
                len: 4,
            };
            face.corners[..4].copy_from_slice(&[
                inc_center + ep + eq,
                inc_center - ep + eq,
                inc_center - ep - eq,
                inc_center + ep - eq,
            ]);
            for side in (0..3).filter(|&s| s != k) {
                let u = reference.axes[side];
                let (c, h) = (face_center.dot(u), reference.half[side]);
                face = face.clip(u, c + h).clip(-u, h - c);
            }
            let poly = face.corners();
            // Each corner's share of the clipped face, in the face's own
            // plane: half of the two fan triangles from the centroid it
            // bounds, in units of a full face's corner (a quarter of the
            // smaller face). A full face's four corners carry 1 each, as a
            // box on a plane; a smaller overlap carries less in all; a
            // corner that splits as it crosses a side hands its share on
            // continuously.
            let count = poly.len();
            let centroid = poly.iter().fold(DVec3::ZERO, |sum, v| sum + *v) / count.max(1) as f64;
            let fan = |i: usize| 0.5 * (poly[i] - centroid).cross(poly[(i + 1) % count] - centroid).length();
            let area = |c: &Cuboid, skip: usize| {
                (0..3).filter(|&q| q != skip).map(|q| 2.0 * c.half[q]).product::<f64>()
            };
            let unit = 0.25 * area(reference, k).min(area(incident, m));
            for (i, &v) in poly.iter().enumerate() {
                let below = -(v - face_center).dot(facing);
                let mut corner = pad(v + facing * (0.5 * below), below);
                corner.share = 0.5 * (fan((i + count - 1) % count) + fan(i)) / unit;
                out.push(corner);
            }
        }
    }
    out.resize_with(BOX_SLOTS, || pad(0.5 * (a.center + b.center), 0.0));
    out
}

/// The closest points of two segments, as parameters in `[0, 1]`: Ericson's
/// algorithm, with parallel segments clamped to the middle of their
/// overlap so the answer is deterministic.
fn closest_parameters(p1: DVec3, q1: DVec3, p2: DVec3, q2: DVec3) -> (f64, f64) {
    let (d1, d2) = (q1 - p1, q2 - p2);
    let r = p1 - p2;
    let (a, e, f) = (d1.dot(d1), d2.dot(d2), d2.dot(r));
    if a <= CENTER_EPS && e <= CENTER_EPS {
        return (0.0, 0.0);
    }
    if a <= CENTER_EPS {
        return (0.0, (f / e).clamp(0.0, 1.0));
    }
    let c = d1.dot(r);
    if e <= CENTER_EPS {
        return ((-c / a).clamp(0.0, 1.0), 0.0);
    }
    let b = d1.dot(d2);
    let denom = a * e - b * b;
    // Parallel (or nearly): the overlap is an interval, so take its middle
    // — projecting the second segment's ends onto the first.
    if denom <= CENTER_EPS * a * e {
        let t0 = (p2 - p1).dot(d1) / a;
        let t1 = (q2 - p1).dot(d1) / a;
        let (lo, hi) = (t0.min(t1).max(0.0), t0.max(t1).min(1.0));
        let s = if lo <= hi {
            0.5 * (lo + hi)
        } else {
            // No overlap: the nearer end of the first segment.
            f64::from(t0.min(t1) > 1.0)
        };
        let t = ((b * s + f) / e).clamp(0.0, 1.0);
        return (s, t);
    }
    let s = ((b * f - c * e) / denom).clamp(0.0, 1.0);
    let t = (b * s + f) / e;
    if t < 0.0 {
        ((-c / a).clamp(0.0, 1.0), 0.0)
    } else if t > 1.0 {
        (((b - c) / a).clamp(0.0, 1.0), 1.0)
    } else {
        (s, t)
    }
}

/// Two swept segments: the closest pair of points, their penetration and
/// the normal from the second toward the first; `None` when their axes
/// meet (no normal).
fn swept_swept(
    (a1, b1, r1): (DVec3, DVec3, f64),
    (a2, b2, r2): (DVec3, DVec3, f64),
) -> Option<Candidate> {
    let (s, t) = closest_parameters(a1, b1, a2, b2);
    let c1 = a1 + s * (b1 - a1);
    let c2 = a2 + t * (b2 - a2);
    let d = c1 - c2;
    let distance = d.length();
    if distance <= CENTER_EPS {
        return None;
    }
    let normal = d / distance;
    let depth = r1 + r2 - distance;
    // The middle of the overlap: between the two surface points.
    let point = 0.5 * ((c1 - normal * r1) + (c2 + normal * r2));
    Some(Candidate {
        point,
        normal,
        depth,
        share: 1.0,
        beyond: 0.0,
    })
}

/// How far from parallel two touching profiles' planes may lie: the
/// cosine of the angle between their markers' Z axes, at least (60°).
/// The planes of a planar mechanism are parallel; a small tilt, as a
/// derivative's step makes one, projects the second outline onto the
/// first's plane.
pub const PARALLEL: f64 = 0.5;

/// Why a contact's candidates are undefined.
enum Degenerate {
    /// Two swept shapes' axes meet: no normal.
    AxesMeet,
    /// Two profiles' planes are not parallel.
    Tilted,
    /// A roller's axis lies across its cam's plane.
    Across,
}

/// Two profiles in parallel planes: the second's outline carried into
/// the first's plane, the candidates at the height midway between them.
fn profile_profile(
    (oa, aa, la): (DVec3, &[DVec3; 3], &Outline),
    (ob, ab, lb): (DVec3, &[DVec3; 3], &Outline),
) -> Result<Vec<Candidate>, Degenerate> {
    let in_a = |v: DVec3| DVec2::new(v.dot(aa[0]), v.dot(aa[1]));
    let map = Map2::new(in_a(ab[0]), in_a(ab[1]), in_a(ob - oa));
    if map.determinant().abs() < PARALLEL {
        return Err(Degenerate::Tilted);
    }
    let w = 0.5 * (ob - oa).dot(aa[2]);
    Ok(la
        .against_profile(lb, map)
        .iter()
        .map(|t| profile_candidate(oa, aa, w, t, 1.0))
        .collect())
}

/// Every candidate point of one contact element, in a stable order, or
/// why there is none.
fn candidates(first: &Placed, second: &Placed) -> Result<Vec<Candidate>, Degenerate> {
    let flip = |mut c: Vec<Candidate>| {
        for candidate in &mut c {
            candidate.normal = -candidate.normal;
        }
        c
    };
    match (first, second) {
        (Placed::Swept { a, b, radius }, Placed::Plane { p, n }) => {
            let mut out = vec![sphere_plane(*a, *radius, *p, *n)];
            if *a != *b {
                out.push(sphere_plane(*b, *radius, *p, *n));
            }
            Ok(out)
        }
        (Placed::Box { center, axes, half }, Placed::Plane { p, n }) => Ok(
            corners(*center, axes, *half)
                .iter()
                .map(|c| sphere_plane(*c, 0.0, *p, *n))
                .collect(),
        ),
        (
            Placed::Box {
                center: c1,
                axes: a1,
                half: h1,
            },
            Placed::Box {
                center: c2,
                axes: a2,
                half: h2,
            },
        ) => {
            let cuboid = |center: &DVec3, axes: &[DVec3; 3], half: &DVec3| Cuboid {
                center: *center,
                axes: *axes,
                half: *half,
            };
            Ok(box_box(&cuboid(c1, a1, h1), &cuboid(c2, a2, h2)))
        }
        (Placed::Swept { a, b, radius }, Placed::Box { center, axes, half }) => Ok(if a == b {
            vec![sphere_box(*a, *radius, *center, axes, *half)]
        } else {
            capsule_box(*a, *b, *radius, *center, axes, *half)
        }),
        (Placed::Convex(c), Placed::Plane { p, n }) => {
            Ok(c.vertices().iter().map(|v| sphere_plane(*v, 0.0, *p, *n)).collect())
        }
        (Placed::Swept { a, b, radius }, Placed::Convex(c)) => Ok(if a == b {
            vec![convex::sphere_convex(*a, *radius, c)]
        } else {
            convex::capsule_convex(*a, *b, *radius, c)
        }),
        (Placed::Convex(c), Placed::Convex(d)) => Ok(convex::polytopes(c, d)),
        (Placed::Box { center, axes, half }, Placed::Convex(c)) => {
            Ok(convex::polytopes(&Posed::cuboid(*center, axes, *half), c))
        }
        (Placed::Convex(c), Placed::Box { center, axes, half }) => {
            Ok(convex::polytopes(c, &Posed::cuboid(*center, axes, *half)))
        }
        // A mesh's vertices pressed out of the other geometry.
        (Placed::Mesh(m), Placed::Plane { p, n }) => Ok(m.vertices_against(1.0, |_, v| (-(v - *p).dot(*n), *n))),
        (Placed::Mesh(m), Placed::Swept { a, b, radius }) => Ok(m.vertices_against(1.0, |i, v| {
            let (s, t) = (*a, *b - *a);
            let along = if t == DVec3::ZERO { 0.0 } else { ((v - s).dot(t) / t.length_squared()).clamp(0.0, 1.0) };
            let away = v - (s + along * t);
            let distance = away.length();
            if distance > 0.0 {
                (*radius - distance, away / distance)
            } else {
                (*radius, -m.vertex_normal(i))
            }
        })),
        (Placed::Mesh(m), Placed::Box { center, axes, half }) => Ok(m.vertices_against(1.0, |_, v| {
            let c = sphere_box(v, 0.0, *center, axes, *half);
            (c.depth, c.normal)
        })),
        (Placed::Mesh(m), Placed::Convex(c)) => Ok(m.vertices_against(1.0, |_, v| {
            let c = convex::sphere_convex(v, 0.0, c);
            (c.depth, c.normal)
        })),
        (Placed::Mesh(a), Placed::Mesh(b)) => Ok(mesh::meshes(a, b)),
        (Placed::Mesh(m), Placed::Cylinder(c)) => Ok(m.vertices_against(1.0, |_, v| {
            let (distance, _, normal) = c.surface(v);
            (-distance, normal)
        })),
        // A cylinder (`cylinder`): its own reach against every geometry.
        (Placed::Cylinder(c), Placed::Plane { p, n }) => Ok(c.against_plane(*p, *n)),
        (Placed::Swept { a, b, radius }, Placed::Cylinder(c)) => Ok(if a == b {
            vec![convex::sphere_against(*a, *radius, c.surface(*a))]
        } else {
            convex::capsule_against(*a, *b, *radius, |x| c.surface(x))
        }),
        (Placed::Cylinder(c), Placed::Cylinder(d)) => Ok(c.against_cylinder(d)),
        (Placed::Cylinder(c), Placed::Convex(d)) => Ok(c.against_polytope(d)),
        (Placed::Convex(d), Placed::Cylinder(c)) => Ok(flip(c.against_polytope(d))),
        (Placed::Cylinder(c), Placed::Box { center, axes, half }) => {
            Ok(c.against_polytope(&Posed::cuboid(*center, axes, *half)))
        }
        (Placed::Box { center, axes, half }, Placed::Cylinder(c)) => {
            Ok(flip(c.against_polytope(&Posed::cuboid(*center, axes, *half))))
        }
        (Placed::Swept { a, radius, .. }, Placed::Profile { origin, axes, outline }) => {
            // A sphere or a point (the pairing gate admits no capsule):
            // the disc it cuts from the profile's plane.
            let (centre, w) = in_profile(*origin, axes, *a);
            Ok(
                outline
                    .against_disc(centre, *radius)
                    .iter()
                    .map(|t| profile_candidate(*origin, axes, w, t, -1.0))
                    .collect(),
            )
        }
        (Placed::Cylinder(c), Placed::Profile { origin, axes, outline }) => {
            // A roller: each end's circle against the outline, as a ball's
            // disc, at the end's height along the extrusion. A line contact
            // through its two ends; a roller tilted off the cam's Z presses
            // one end deeper (its ends taken as round, true to second order
            // in the tilt).
            if c.axes[2].dot(axes[2]).abs() < PARALLEL {
                return Err(Degenerate::Across);
            }
            let mut out = Vec::with_capacity(2 * outline.candidates());
            for side in [-1.0, 1.0] {
                let (centre, w) = in_profile(*origin, axes, c.center + side * c.half * c.axes[2]);
                out.extend(
                    outline
                        .against_disc(centre, c.radius)
                        .iter()
                        .map(|t| profile_candidate(*origin, axes, w, t, -1.0)),
                );
            }
            Ok(out)
        }
        (Placed::Profile { origin, axes, outline }, Placed::Plane { p, n }) => {
            let (o, w) = in_profile(*origin, axes, *p);
            let across = DVec2::new(n.dot(axes[0]), n.dot(axes[1]));
            Ok(if across.length() > 1e-12 {
                outline
                    .against_face(o, across.normalize())
                    .iter()
                    .map(|t| profile_candidate(*origin, axes, w, t, 1.0))
                    .collect()
            } else {
                // A face in the profile's own plane meets no edge of it.
                (0..outline.candidates())
                    .map(|_| Candidate {
                        point: *origin,
                        normal: *n,
                        depth: -1.0,
                        share: 0.0,
                        beyond: 0.0,
                    })
                    .collect()
            })
        }
        (
            Placed::Profile {
                origin: oa,
                axes: aa,
                outline: la,
            },
            Placed::Profile {
                origin: ob,
                axes: ab,
                outline: lb,
            },
        ) => profile_profile((*oa, aa, la), (*ob, ab, lb)),
        (
            Placed::Plane { .. },
            Placed::Swept { .. }
            | Placed::Box { .. }
            | Placed::Cylinder(_)
            | Placed::Convex(_)
            | Placed::Mesh(_)
            | Placed::Profile { .. },
        )
        | (
            Placed::Box { .. } | Placed::Cylinder(_) | Placed::Convex(_) | Placed::Profile { .. },
            Placed::Swept { .. },
        )
        | (Placed::Profile { .. }, Placed::Cylinder(_))
        | (Placed::Swept { .. } | Placed::Box { .. } | Placed::Cylinder(_) | Placed::Convex(_), Placed::Mesh(_)) => {
            candidates(second, first).map(flip)
        }
        (
            Placed::Swept {
                a: a1,
                b: b1,
                radius: r1,
            },
            Placed::Swept {
                a: a2,
                b: b2,
                radius: r2,
            },
        ) => swept_swept((*a1, *b1, *r1), (*a2, *b2, *r2))
            .map(|c| vec![c])
            .ok_or(Degenerate::AxesMeet),
        _ => unreachable!("validation admits only the supported pairs"),
    }
}

/// Whether this pair of geometries has a contact model; `Err` names what
/// is missing (the validation gate reports it). The pairs admitted here
/// are the ones [`candidates`] resolves.
pub(crate) fn supported(
    first: &ContactGeometry,
    second: &ContactGeometry,
) -> Result<(), &'static str> {
    use Class::*;
    let follower = |g: &ContactGeometry| {
        matches!(
            g,
            ContactGeometry::Point { .. }
                | ContactGeometry::Sphere { .. }
                | ContactGeometry::Cylinder { .. }
                | ContactGeometry::Plane { .. }
                | ContactGeometry::Profile { .. }
        )
    };
    match (first.class(), second.class()) {
        (Plane, Plane) => Err(
            "two planes are unbounded half-spaces: unless parallel they overlap without bound, so there is no penetration to push back",
        ),
        (Profile, _) | (_, Profile) if !(follower(first) && follower(second)) => Err(
            "a cam profile touches a point, a sphere, a cylinder, a plane or another profile (knife-edge, ball and cylinder roller, flat-faced and profiled followers)",
        ),
        (Mesh, _) | (_, Mesh)
            if matches!(first, ContactGeometry::Point { .. }) || matches!(second, ContactGeometry::Point { .. }) =>
        {
            Err("a mesh touches through the area its vertices carry, and a point encloses none: give the point a radius (a sphere)")
        }
        _ => Ok(()),
    }
}

/// The velocity of the world point `at` on the body of `marker`.
fn point_velocity(problem: &Problem, params: &[f64], vel: &[Twist], marker: MarkerId, at: DVec3) -> DVec3 {
    let slot = problem.marker_slot(marker);
    vel[slot].point_velocity(at - read_pose(params, slot).0)
}

/// One contact element's candidate points at an instant, in order;
/// [`codes::DEGENERATE_FORCE`] when two swept shapes' axes meet.
fn resolve(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    (id, name): (ForceId, &str),
    first: &ContactGeometry,
    second: &ContactGeometry,
) -> Result<Vec<Candidate>, MbdError> {
    let placed = (
        place(problem, params, vel, first),
        place(problem, params, vel, second),
    );
    candidates(&placed.0, &placed.1).map_err(|why| match why {
        Degenerate::AxesMeet => MbdError::new(
            codes::DEGENERATE_FORCE,
            format!(
                "contact {} ({name}): the two geometries' axes meet, so the contact normal is undefined",
                id.0
            ),
            "separate the geometries, or lower the stiffness so they cannot pass through each other",
        ),
        Degenerate::Tilted => MbdError::new(
            codes::DEGENERATE_FORCE,
            format!(
                "contact {} ({name}): the two cam profiles' planes are not parallel, so their outlines do not meet in one plane",
                id.0
            ),
            "two profiles touch in a planar mechanism: keep their markers' Z axes parallel",
        ),
        Degenerate::Across => MbdError::new(
            codes::DEGENERATE_FORCE,
            format!(
                "contact {} ({name}): the cylinder's axis lies across the cam profile's plane, so it is no roller on it",
                id.0
            ),
            "a cylinder meets a cam profile as a roller: keep its axis along the profile marker's Z",
        ),
    })
}

/// The closing speed at a candidate point: the first geometry moving
/// against the normal, relative to the second.
fn closing_at(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    (first, second): (MarkerId, MarkerId),
    candidate: &Candidate,
) -> f64 {
    let relative = point_velocity(problem, params, vel, first, candidate.point)
        - point_velocity(problem, params, vel, second, candidate.point);
    -relative.dot(candidate.normal)
}

/// One contact element's loads at an instant (the candidate points in
/// order, including the ones carrying nothing).
fn evaluate(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    element: &ForceElement,
) -> Result<Vec<ContactLoad>, MbdError> {
    let ForceElement::Contact {
        id,
        name,
        first,
        second,
        impact,
        friction,
    } = element
    else {
        return Ok(Vec::new());
    };
    let candidates = resolve(problem, params, vel, (*id, name), first, second)?;
    let spin = |m: MarkerId| vel[problem.marker_slot(m)].angular;
    let relative_spin = spin(first.marker()) - spin(second.marker());
    let origin = problem.marker_point(params, first.marker());
    let mut out = Vec::new();
    for (index, candidate) in candidates.into_iter().enumerate() {
        let relative = point_velocity(problem, params, vel, first.marker(), candidate.point)
            - point_velocity(problem, params, vel, second.marker(), candidate.point);
        // Closing: the first geometry moving against the normal.
        let closing = -relative.dot(candidate.normal);
        let normal_force = candidate.share * impact.force(candidate.depth, closing);
        let tangential = relative + closing * candidate.normal;
        let slip = tangential.length();
        let friction_force = match friction {
            Some(f) if normal_force > 0.0 && slip > SLIP_EPS => {
                -f.coefficient(slip) * normal_force * tangential / slip
            }
            _ => DVec3::ZERO,
        };
        let n = candidate.normal;
        let about_normal = relative_spin.dot(n) * n;
        let couple = |c: Option<FrictionCouple>, w: DVec3| match c {
            Some(c) if normal_force > 0.0 => c.against(w, normal_force),
            _ => DVec3::ZERO,
        };
        let rolling_torque = couple(friction.and_then(|f| f.rolling), relative_spin - about_normal);
        let spin_torque = couple(friction.and_then(|f| f.spin), about_normal);
        let force = normal_force * n + friction_force;
        let torque = (candidate.point - origin).cross(force) + rolling_torque + spin_torque;
        out.push(ContactLoad {
            force_element: *id,
            index,
            point: candidate.point,
            normal: candidate.normal,
            depth: candidate.depth,
            closing,
            normal_force,
            slip,
            friction_force,
            rolling_torque,
            spin_torque,
            torque,
            share: candidate.share,
        });
    }
    Ok(out)
}

/// Add one contact element's loads to the per-slot applied loads `q`
/// (force, torque about the body origin): the normal force and the
/// friction act on the first geometry's body at the contact point, and the
/// equal and opposite load on the second's at the same point.
pub(crate) fn apply(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    element: &ForceElement,
    q: &mut [Twist],
) -> Result<(), MbdError> {
    let ForceElement::Contact { first, second, .. } = element else {
        return Ok(());
    };
    for load in evaluate(problem, params, vel, element)? {
        let force = load.normal_force * load.normal + load.friction_force;
        if force == DVec3::ZERO {
            continue;
        }
        point_force(problem, params, q, first.marker(), load.point, force);
        point_force(problem, params, q, second.marker(), load.point, -force);
        let slot = |m: MarkerId| problem.marker_slot(m);
        for couple in [load.rolling_torque, load.spin_torque] {
            if couple != DVec3::ZERO {
                q[slot(first.marker())].angular += couple;
                q[slot(second.marker())].angular -= couple;
            }
        }
    }
    Ok(())
}

/// Every contact load at an instant, in force-element id order.
pub(crate) fn contact_report(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
) -> Result<Vec<ContactLoad>, MbdError> {
    let mut out = Vec::new();
    for element in problem.sys.forces.values() {
        out.extend(evaluate(problem, params, vel, element)?);
    }
    Ok(out)
}

/// What the integrator's contact-event control watches at an instant:
/// per contact element, each candidate point's geometric penetration and
/// its rate, the closing speed — a box or a convex polyhedron against a
/// box or a convex polyhedron only its deepest slot, as its slots follow
/// the clipped polygon rather than a feature, and a mesh against anything
/// only its deepest vertex (its many vertices touch down one after
/// another; locating each would crawl). Same length and order at every
/// instant.
pub(crate) fn watched(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
) -> Result<Vec<(f64, f64)>, MbdError> {
    let mut out = Vec::new();
    for element in problem.sys.forces.values() {
        let ForceElement::Contact {
            id,
            name,
            first,
            second,
            ..
        } = element
        else {
            continue;
        };
        let points = resolve(problem, params, vel, (*id, name), first, second)?;
        let markers = (first.marker(), second.marker());
        let watch = |c: &Candidate| (c.depth + c.beyond, closing_at(problem, params, vel, markers, c));
        let solid = |c: Class| matches!(c, Class::Box | Class::Cylinder | Class::Convex);
        let meshed = matches!(first.class(), Class::Mesh) || matches!(second.class(), Class::Mesh);
        if meshed || (solid(first.class()) && solid(second.class())) {
            let deepest = points
                .iter()
                .max_by(|a, b| a.depth.total_cmp(&b.depth))
                .expect("a pair of solids has its slots");
            out.push(watch(deepest));
        } else if let (ContactGeometry::Profile { segments: sa, .. }, ContactGeometry::Profile { segments: sb, .. }) =
            (first, second)
        {
            // One depth: the deepest corner or carrying pair (`cam`'s
            // notes); none only where no corner is and no pair can carry:
            // two discs with one centre, the normal undefined.
            let corners = Outline::shared(sa)
                .and_then(|a| Outline::shared(sb).map(|b| a.corner_candidates(&b)))
                .expect("validated profiles");
            let deepest = points
                .iter()
                .enumerate()
                .filter(|(i, c)| *i < corners || c.share > 0.0)
                .map(|(_, c)| c)
                .max_by(|a, b| a.depth.total_cmp(&b.depth));
            out.push(deepest.map_or((-1.0, 0.0), watch));
        } else {
            out.extend(points.iter().map(watch));
        }
    }
    Ok(out)
}

/// The elastic energy one contact element stores at a pose (the penalty's
/// `k·d^(e+1)/(e+1)`; the damping and friction are not potentials — their
/// work is audited through [`crate::power`]).
pub(crate) fn element_energy(
    problem: &Problem,
    params: &[f64],
    vel: &[Twist],
    element: &ForceElement,
) -> Result<f64, MbdError> {
    let ForceElement::Contact { impact, .. } = element else {
        return Ok(0.0);
    };
    let mut total = 0.0;
    for load in evaluate(problem, params, vel, element)? {
        total += load.share * impact.energy(load.depth);
    }
    Ok(total)
}

/// Whether a contact element's numbers are usable.
pub(crate) fn check(
    first: &ContactGeometry,
    second: &ContactGeometry,
    impact: &Impact,
    friction: &Option<ContactFriction>,
) -> Result<(), &'static str> {
    first.check()?;
    second.check()?;
    impact.check()?;
    if let Some(f) = friction {
        f.check()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_impact_force_is_continuous_and_never_pulls() {
        let impact = Impact {
            stiffness: 1.0e5,
            exponent: 1.5,
            damping: 50.0,
            damping_depth: 1.0e-4,
        };
        assert_eq!(impact.force(0.0, 1.0), 0.0);
        assert_eq!(impact.force(-1.0e-6, 1.0), 0.0);
        // The damping ramps in, so first touch is a pure spring.
        assert!(impact.force(1.0e-12, 10.0) < 1.0e-6);
        // Separating fast cannot pull the bodies together.
        assert_eq!(impact.force(1.0e-5, -1.0e6), 0.0);
        // The spring part is the closed form.
        let d = 1.0e-3;
        close(
            impact.force(d, 0.0),
            1.0e5 * d.powf(1.5),
            1.0e-12,
            "spring force",
        );
        // The energy is the integral of the spring part.
        let steps = 200_000;
        let mut work = 0.0;
        for k in 0..steps {
            let x = d * (k as f64 + 0.5) / steps as f64;
            work += impact.force(x, 0.0) * d / steps as f64;
        }
        close(impact.energy(d), work, 1.0e-6, "stored energy");
    }

    #[test]
    fn parallel_capsules_touch_in_the_middle_of_their_overlap() {
        // Two parallel segments along X, overlapping over [0, 1].
        let (s, t) = closest_parameters(
            DVec3::new(-1.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
            DVec3::new(0.0, 0.1, 0.0),
            DVec3::new(2.0, 0.1, 0.0),
        );
        let c1 = DVec3::new(-1.0, 0.0, 0.0) + s * DVec3::new(2.0, 0.0, 0.0);
        let c2 = DVec3::new(0.0, 0.1, 0.0) + t * DVec3::new(2.0, 0.0, 0.0);
        close(c1.x, 0.5, 1.0e-12, "overlap middle on the first");
        close(c2.x, 0.5, 1.0e-12, "overlap middle on the second");
        close((c1 - c2).length(), 0.1, 1.0e-12, "closest distance");
    }

    #[test]
    fn crossed_segments_meet_at_their_crossing() {
        let (s, t) = closest_parameters(
            DVec3::new(-1.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
            DVec3::new(0.0, -1.0, 0.2),
            DVec3::new(0.0, 1.0, 0.2),
        );
        close(s, 0.5, 1.0e-12, "crossing on the first");
        close(t, 0.5, 1.0e-12, "crossing on the second");
    }

    fn close(a: f64, b: f64, tol: f64, what: &str) {
        assert!((a - b).abs() <= tol * (1.0 + b.abs()), "{what}: {a} vs {b}");
    }
}
