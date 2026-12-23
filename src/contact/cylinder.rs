//! Cylinders ([`super::ContactGeometry::Cylinder`]): a disc of `radius`
//! swept along the marker's Z from `−half` to `+half`, flat at its ends.
//!
//! Its features, all exact (no facets): two **ends**, each a face of four
//! as a box's is, its square of rim points (the one deepest toward the
//! other geometry, then one each quarter turn on) carrying the full law
//! at each; a **side**, which touches along a line whose two ends carry the
//! full law each, as a capsule's two end spheres; and two **rims**, which
//! touch at a point.
//!
//! - **A plane** meets each end's square. A cylinder standing on an end
//!   rests on that end's four; one lying on its side rests on the deepest
//!   point of each rim, and rolls on them exactly. Upright, the deepest
//!   direction is undefined and the marker's X stands for it: four points a
//!   quarter turn apart give the same force and the same restoring couple
//!   (`2·k·r²` for a linear law) whichever way they face. No layout of
//!   points on the rim gives more couple for its force: a footprint's
//!   points at its edge are its stiffest against tilting.
//! - **A point or a sphere** meets its nearest point (from inside, out
//!   through the nearest face); **a capsule** its two ends and its axis's
//!   deepest point, as against a box; **a mesh**'s vertices are pressed
//!   out of it.
//! - **A box or a convex polyhedron** meets it by the separating-axis test
//!   on the cylinder's own reach (its support function): the polyhedron's
//!   faces, the cylinder's ends, its side (the polyhedron's corners and
//!   edges seen along the axis) and each of the polyhedron's edges against
//!   a rim (the least overlap over the edge's arc of normals). The least
//!   overlap is the contact normal, a flat axis (a face or an end) taken
//!   over a curved one unless that is clearly smaller
//!   ([`super::EDGE_BIAS`]). Then:
//!   - on a face, the end facing it clipped against the face, each corner
//!     carrying its share of the clipped area (a whole end 4); or, the side
//!     facing it, the side's line clipped to the face, its two ends at the
//!     full law (on a face larger than it, exactly as on a plane);
//!   - on an end, the polyhedron's face most opposed to it clipped against
//!     the end, taken as the polygon of [`DISC_SIDES`] sides about the rim;
//!   - on the side, the polyhedron's edge nearest the axis, within the
//!     cylinder's length: its two ends and its deepest point, which carries
//!     only the penetration beyond them, as a capsule's axis on a box;
//!   - a rim on an edge, one point.
//! - **A cam profile** ([`crate::cam`]): a roller, its axis along the
//!   profile's Z. Each end's circle meets the outline as a ball's disc
//!   does, at the end's height along the extrusion: a line contact through
//!   its two ends. A roller tilted off the profile's Z presses one end
//!   deeper (its ends taken as round, true to second order in the tilt); one
//!   whose axis lies across the profile's plane (past 60°) is no roller,
//!   `degenerate_force`.
//! - **Another cylinder** the same way: the four ends, each side (the least
//!   overlap over the directions across its axis) and rim against rim (a
//!   local search over the directions). Two sides crossed meet at one point
//!   and parallel along a line, whatever either's turn about its axis; an
//!   end on an end as an end on a face.

use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use glam::DVec3;

use super::convex::{clip, deepest_along, Posed};
use super::{sphere_plane, Candidate, EDGE_BIAS};

/// Sides of the polygon an end is taken as where it is the face clipped
/// against: its sides touch the rim, so it holds the disc and reaches past
/// it by at most `r·(1/cos(π/DISC_SIDES) − 1)`, 0.48 % of the radius.
pub(super) const DISC_SIDES: usize = 32;

/// Candidates against another cylinder: an end's square clipped by the
/// other's end polygon has at most this many corners.
pub(super) const PAIR_SLOTS: usize = 4 + DISC_SIDES;

/// Samples along a one-parameter family of normals before the least
/// overlap among them is refined.
const SAMPLES: usize = 32;

/// Golden-section steps refining a sampled least overlap: the bracket
/// shrinks below rounding.
const GOLDEN_STEPS: usize = 80;

/// Past this cosine between the axis and the contact normal (45°), an end
/// faces the other geometry; short of it, the side does.
const FACING: f64 = FRAC_1_SQRT_2;

/// Directions whose sine is below this are parallel.
const PARALLEL: f64 = 1.0e-9;

/// The first and the last step of the search over directions for rim
/// against rim (radians).
const FIRST_TURN: f64 = 0.25;
const LAST_TURN: f64 = 1.0e-10;

/// The most rounds of that search.
const COMPASS_MOVES: usize = 2000;

/// Directions in the lattice the search for rim against rim starts from,
/// and how many of its best it starts from.
const LATTICE: usize = 128;
const LATTICE_STARTS: usize = 1;

/// A rim-against-rim normal is taken only where it overlaps less than the
/// ends and the sides by more than this, relative to the two radii: the
/// searches' own rounding is no rim contact.
const RIM_GAIN: f64 = 1.0e-9;

/// Overlaps this close (relative) are a tie between a searched direction
/// and an exact one.
const TIE: f64 = 1.0e-12;

/// Below this, a plane's normal has no direction across an end (the
/// cylinder stands upright on it).
const UPRIGHT: f64 = 1.0e-9;

/// Below this distance from the axis, a point has no radial direction.
const ON_AXIS: f64 = 1.0e-15;

/// A cylinder placed in the world.
pub(crate) struct Cylinder {
    pub(super) center: DVec3,
    pub(super) axes: [DVec3; 3],
    pub(super) radius: f64,
    pub(super) half: f64,
}

/// The separating axis of a cylinder against a convex polyhedron, and its
/// normal pushing the cylinder.
#[derive(Clone, Copy)]
enum Solid {
    /// The polyhedron's face.
    Face(usize),
    /// The cylinder's end at `side` (±1).
    End(f64),
    /// Across the axis toward `u`, where the polyhedron's corner or edge
    /// comes nearest.
    Side(DVec3, Nearest),
    /// A rim against one of the polyhedron's edges.
    Rim,
}

/// What of a polyhedron comes nearest a cylinder's axis.
#[derive(Clone, Copy)]
enum Nearest {
    Corner(usize),
    Edge(usize),
}

/// The separating axis of a cylinder against another.
#[derive(Clone, Copy)]
enum Pair {
    /// The other's end at `side` faces this one.
    TheirEnd(f64),
    /// This one's end at `side` faces the other.
    MyEnd(f64),
    /// This one's side, toward `u` across its axis.
    MySide(DVec3),
    /// The other's side, toward `u` across its axis.
    TheirSide(DVec3),
    /// Rim against rim.
    Rims,
}

/// An axis: its overlap (positive when penetrating), what it is, and its
/// unit normal pushing the first geometry.
type Axis<T> = (f64, T, DVec3);

impl Cylinder {
    /// The signed distance from `x` to the surface (negative inside), the
    /// surface point nearest `x`, and the unit normal from it toward `x`;
    /// from inside, through the nearest face (the side or an end).
    pub(super) fn surface(&self, x: DVec3) -> (f64, DVec3, DVec3) {
        let [ex, _, ez] = self.axes;
        let d = x - self.center;
        let z = d.dot(ez);
        let radial = d - z * ez;
        let rho = radial.length();
        let out = if rho > ON_AXIS * self.radius { radial / rho } else { ex };
        let side = if z < 0.0 { -1.0 } else { 1.0 };
        let (dr, dz) = (rho - self.radius, z.abs() - self.half);
        if dr <= 0.0 && dz <= 0.0 {
            // Inside: out through the nearer face.
            return if dr >= dz {
                (dr, self.center + z * ez + self.radius * out, out)
            } else {
                (dz, self.center + radial + side * self.half * ez, side * ez)
            };
        }
        // Outside: the nearest point of the solid, clamped to it.
        let q = self.center + z.clamp(-self.half, self.half) * ez + rho.min(self.radius) * out;
        let gap = x - q;
        let distance = gap.length();
        (distance, q, gap / distance)
    }

    /// Each end's square against a surface whose normal `n` points toward
    /// the cylinder: the rim point deepest along `−n`, then one each quarter
    /// turn on; the end at `−half` first. Upright (`n` along the axis) the
    /// marker's X stands for the deepest direction.
    pub(super) fn squares(&self, n: DVec3) -> [[DVec3; 4]; 2] {
        let [ex, _, ez] = self.axes;
        let down = -(n - n.dot(ez) * ez);
        let first = if down.length() > UPRIGHT { down.normalize() } else { ex };
        let second = ez.cross(first);
        let (u, v) = (self.radius * first, self.radius * second);
        [-1.0, 1.0].map(|side| {
            let end = self.center + side * self.half * ez;
            [end + u, end + v, end - u, end - v]
        })
    }

    /// Against a plane through `p` with outward normal `n`: each end's
    /// square (the module notes), the end at `−half` first.
    pub(super) fn against_plane(&self, p: DVec3, n: DVec3) -> Vec<Candidate> {
        self.squares(n)
            .iter()
            .flatten()
            .map(|rim| sphere_plane(*rim, 0.0, p, n))
            .collect()
    }

    /// How far it reaches along the unit `d` (its support function). The
    /// part of `d` across the axis is taken as a length, not as
    /// `√(1 − (a·d)²)`, which near the axis turns rounding into `r·1e-8`.
    fn reach(&self, d: DVec3) -> f64 {
        let ez = self.axes[2];
        let along = ez.dot(d);
        self.center.dot(d) + self.half * along.abs() + self.radius * (d - along * ez).length()
    }

    /// The rim point reaching farthest along `d`.
    fn farthest(&self, d: DVec3) -> DVec3 {
        let ez = self.axes[2];
        let along = ez.dot(d);
        let across = d - along * ez;
        let length = across.length();
        let rim = if length > UPRIGHT {
            across * (self.radius / length)
        } else {
            self.radius * self.axes[0]
        };
        let end = if along < 0.0 { -self.half } else { self.half };
        self.center + end * ez + rim
    }

    /// `x`'s unit direction across the axis (the marker's X on it) and its
    /// distance from the axis.
    fn across(&self, x: DVec3) -> (DVec3, f64) {
        let d = x - self.center;
        let radial = d - d.dot(self.axes[2]) * self.axes[2];
        let rho = radial.length();
        let direction = if rho > ON_AXIS * self.radius { radial / rho } else { self.axes[0] };
        (direction, rho)
    }

    /// The end at `side` (±1): its centre and outward normal.
    fn end(&self, side: f64) -> (DVec3, DVec3) {
        (self.center + side * self.half * self.axes[2], side * self.axes[2])
    }

    /// The side planes (outward normal, offset) of the polygon of
    /// [`DISC_SIDES`] sides about the axis whose sides touch the rim.
    fn disc(&self) -> Vec<(DVec3, f64)> {
        let [ex, ey, _] = self.axes;
        (0..DISC_SIDES)
            .map(|k| {
                let (s, c) = (TAU * k as f64 / DISC_SIDES as f64).sin_cos();
                let o = c * ex + s * ey;
                (o, o.dot(self.center) + self.radius)
            })
            .collect()
    }

    /// The planes of its two ends (outward normal, offset).
    fn slab(&self) -> [(DVec3, f64); 2] {
        let ez = self.axes[2];
        let middle = ez.dot(self.center);
        [(ez, middle + self.half), (-ez, self.half - middle)]
    }

    /// The least of `f` over the unit directions across the axis, and
    /// where: [`SAMPLES`] samples round the circle, the least refined, and
    /// the `exact` directions as they are, kept on a tie (a search finds a
    /// least's place only to about `√ε`).
    fn least_across(&self, f: impl Fn(DVec3) -> f64, exact: &[DVec3]) -> (f64, DVec3) {
        let [ex, ey, _] = self.axes;
        let direction = |t: f64| {
            let (s, c) = t.sin_cos();
            c * ex + s * ey
        };
        let step = TAU / SAMPLES as f64;
        let g = |t: f64| f(direction(t));
        let mut best = (0.0, f64::INFINITY);
        for k in 0..SAMPLES {
            let t = step * k as f64;
            let v = g(t);
            if v < best.1 {
                best = (t, v);
            }
        }
        let refined = golden(&g, best.0 - step, best.0 + step);
        if refined.1 < best.1 {
            best = refined;
        }
        let mut out = (best.1, direction(best.0));
        let tie = TIE * (1.0 + out.0.abs());
        let mut taken = false;
        for u in exact {
            let v = f(*u);
            if v < out.0 || (!taken && v <= out.0 + tie) {
                (out, taken) = ((v, *u), true);
            }
        }
        out
    }

    /// Against a convex polyhedron (a box as one): the separating-axis test
    /// of the module notes, the normals pushing the cylinder; always
    /// [`polytope_slots`] candidates, the unused ones carrying nothing.
    pub(super) fn against_polytope(&self, p: &Posed) -> Vec<Candidate> {
        let slots = polytope_slots(p);
        let [flat, curved] = self.polytope_axes(p);
        let (depth, axis, n) = choose(flat, curved);
        let vertices = p.vertices();
        let middle = 0.5 * (self.center + vertices.iter().sum::<DVec3>() / vertices.len() as f64);
        let mut out = Vec::with_capacity(slots);
        if depth >= 0.0 {
            match axis {
                Solid::Face(f) => self.on_face(p, f, &mut out),
                Solid::End(side) => self.end_against(p, side, &mut out),
                Solid::Side(u, nearest) => {
                    let (i0, i1) = nearest_edge(p, self.center, u, nearest);
                    out.extend(self.line_into_side(vertices[i0], vertices[i1], -1.0).into_iter().flatten());
                }
                Solid::Rim => out.push(at(self.farthest(-n), n, depth, n, 1.0)),
            }
        }
        let fill = if depth < 0.0 { depth } else { 0.0 };
        out.truncate(slots);
        out.resize_with(slots, || at(middle, n, fill, n, 1.0));
        out
    }

    /// The least-overlap flat axis (a face of the polyhedron, an end of
    /// the cylinder) and curved one (the side, a rim on an edge).
    fn polytope_axes(&self, p: &Posed) -> [Axis<Solid>; 2] {
        let (c, r, h) = (self.center, self.radius, self.half);
        let vertices = p.vertices();
        let mut flat = (f64::INFINITY, Solid::Face(0), DVec3::Z);
        for f in 0..p.face_count() {
            let (n, offset, _, _) = p.face(f);
            let overlap = offset + self.reach(-n);
            if overlap < flat.0 {
                flat = (overlap, Solid::Face(f), n);
            }
        }
        for side in [-1.0, 1.0] {
            let (end, m) = self.end(side);
            let lowest = vertices.iter().fold(f64::INFINITY, |l, v| l.min(m.dot(*v)));
            let overlap = m.dot(end) - lowest;
            // Strictly less: a face on an end is the polyhedron's face.
            if overlap < flat.0 {
                flat = (overlap, Solid::End(side), -m);
            }
        }
        let mut curved = (f64::INFINITY, Solid::Rim, DVec3::Z);
        // The side: the polyhedron seen along the axis, where it comes
        // nearest — toward a corner, or square to an edge.
        let nearest = |u: DVec3| vertices.iter().fold(f64::INFINITY, |l, v| l.min(u.dot(*v - c)));
        for (i, v) in vertices.iter().enumerate() {
            let (u, rho) = self.across(*v);
            let overlap = r - nearest(u);
            if rho > ON_AXIS * r && overlap < curved.0 {
                curved = (overlap, Solid::Side(u, Nearest::Corner(i)), -u);
            }
        }
        let edges: Vec<([usize; 2], [usize; 2])> = p.edges().collect();
        let ez = self.axes[2];
        for (j, ([i0, i1], _)) in edges.iter().enumerate() {
            let e = vertices[*i1] - vertices[*i0];
            let t = ez.cross(e);
            if t.length() <= PARALLEL * e.length() {
                continue;
            }
            for u in [t.normalize(), -t.normalize()] {
                let overlap = r - nearest(u);
                if overlap < curved.0 {
                    curved = (overlap, Solid::Side(u, Nearest::Edge(j)), -u);
                }
            }
        }
        // A rim on an edge: the least over the edge's arc of normals, from
        // one face's to the other's. Only an edge within reach can be the
        // contact: its point on the least overlap's normal lies within the
        // penetration of the cylinder (at most the least flat overlap), or
        // apart, within their separation of it (at most the distance from
        // the cylinder's centre to the polyhedron).
        let within = (r * r + h * h).sqrt() + flat.0.max(p.surface(c).0).max(0.0);
        for ([i0, i1], [f0, f1]) in &edges {
            let (q0, q1) = (vertices[*i0], vertices[*i1]);
            if segment_distance(c, q0, q1) > within {
                continue;
            }
            let (n0, n1) = (p.face(*f0).0, p.face(*f1).0);
            let w = (n1 - n1.dot(n0) * n0).normalize_or_zero();
            if w == DVec3::ZERO {
                continue;
            }
            let span = n1.dot(w).atan2(n1.dot(n0));
            let normal = |t: f64| {
                let (s, co) = t.sin_cos();
                co * n0 + s * w
            };
            let (t, overlap) = least_on(&|t| normal(t).dot(q0) + self.reach(-normal(t)), 0.0, span);
            // Clearly less only: where the arc meets the side's direction
            // the side is the contact, found exactly.
            if overlap < curved.0 - TIE * (1.0 + curved.0.abs()) {
                curved = (overlap, Solid::Rim, normal(t));
            }
        }
        [flat, curved]
    }

    /// On the polyhedron's face `f`: the end facing it clipped against it,
    /// or the side's line facing it clipped to it.
    fn on_face(&self, p: &Posed, f: usize, out: &mut Vec<Candidate>) {
        let (n, offset, corners, area) = p.face(f);
        let vertices = p.vertices();
        let count = corners.len();
        let sides: Vec<(DVec3, f64)> = (0..count)
            .map(|k| {
                let (u, w) = (vertices[corners[k]], vertices[corners[(k + 1) % count]]);
                let outward = (w - u).cross(n);
                (outward, outward.dot(u))
            })
            .collect();
        let below = |x: DVec3| offset - n.dot(x);
        let along = self.axes[2].dot(n);
        let squares = self.squares(n);
        if along.abs() >= FACING {
            let mut polygon = squares[usize::from(along < 0.0)].to_vec();
            for (o, d) in &sides {
                polygon = clip(&polygon, *o, *d);
            }
            let unit = (0.5 * self.radius * self.radius).min(area / count as f64);
            for (x, share) in polygon.iter().zip(shares(&polygon, unit)) {
                out.push(at(*x, n, below(*x), n, share));
            }
        } else if let Some(ends) = clip_segment(squares[0][0], squares[1][0], &sides) {
            for x in ends {
                out.push(at(x, n, below(x), n, 1.0));
            }
        }
    }

    /// The end at `side` against the polyhedron's face most opposed to it,
    /// clipped against the end.
    fn end_against(&self, p: &Posed, side: f64, out: &mut Vec<Candidate>) {
        let (end, m) = self.end(side);
        let vertices = p.vertices();
        let opposed = (0..p.face_count())
            .min_by(|a, b| p.face(*a).0.dot(m).total_cmp(&p.face(*b).0.dot(m)))
            .expect("a polyhedron has faces");
        let (_, _, corners, area) = p.face(opposed);
        let mut polygon: Vec<DVec3> = corners.iter().map(|&i| vertices[i]).collect();
        for (o, d) in self.disc() {
            polygon = clip(&polygon, o, d);
        }
        let unit = (area / corners.len() as f64).min(0.25 * PI * self.radius * self.radius);
        let plane = m.dot(end);
        for (x, share) in polygon.iter().zip(shares(&polygon, unit)) {
            out.push(at(*x, m, plane - m.dot(*x), -m, share));
        }
    }

    /// A line of the other geometry (a polyhedron's edge, another
    /// cylinder's side) pressed into this one's side: clipped to its
    /// length, its two ends and its deepest point (which carries only the
    /// penetration beyond the ends), each pushed out across the axis. The
    /// normals are `push` times the direction out from the axis: −1 when
    /// they push this cylinder, +1 the other geometry.
    fn line_into_side(&self, a: DVec3, b: DVec3, push: f64) -> Option<[Candidate; 3]> {
        let [x0, x1] = clip_segment(a, b, &self.slab())?;
        let point = |x: DVec3| {
            let (out, rho) = self.across(x);
            at(x, out, self.radius - rho, push * out, 1.0)
        };
        let ends = [point(x0), point(x1)];
        let t = deepest_along(x0, x1, |x| self.across(x).1 - self.radius);
        let mut middle = point(x0 + t * (x1 - x0));
        middle.beyond = ends[0].depth.max(ends[1].depth).max(0.0);
        middle.depth -= middle.beyond;
        let [first, second] = ends;
        Some([first, second, middle])
    }

    /// Against another cylinder: the separating-axis test of the module
    /// notes, the normals pushing this one; always [`PAIR_SLOTS`]
    /// candidates, the unused ones carrying nothing.
    pub(super) fn against_cylinder(&self, other: &Cylinder) -> Vec<Candidate> {
        let [flat, curved] = self.pair_axes(other);
        let (depth, axis, n) = choose(flat, curved);
        let middle = 0.5 * (self.center + other.center);
        let mut out = Vec::with_capacity(PAIR_SLOTS);
        if depth >= 0.0 {
            match axis {
                Pair::TheirEnd(side) => end_meets(other, side, self, 1.0, &mut out),
                Pair::MyEnd(side) => end_meets(self, side, other, -1.0, &mut out),
                Pair::MySide(u) => {
                    let along = other.axes[2].dot(u);
                    if along.abs() > FACING {
                        // The other's end faces this side: a line of this
                        // side on that end.
                        end_meets(other, -along.signum(), self, 1.0, &mut out);
                    } else {
                        let line = other.squares(u);
                        out.extend(self.line_into_side(line[0][0], line[1][0], -1.0).into_iter().flatten());
                    }
                }
                Pair::TheirSide(u) => {
                    let along = self.axes[2].dot(u);
                    if along.abs() > FACING {
                        end_meets(self, -along.signum(), other, -1.0, &mut out);
                    } else {
                        let line = self.squares(u);
                        out.extend(other.line_into_side(line[0][0], line[1][0], 1.0).into_iter().flatten());
                    }
                }
                Pair::Rims => out.push(at(self.farthest(-n), n, depth, n, 1.0)),
            }
        }
        let fill = if depth < 0.0 { depth } else { 0.0 };
        out.truncate(PAIR_SLOTS);
        out.resize_with(PAIR_SLOTS, || at(middle, n, fill, n, 1.0));
        out
    }

    /// The least-overlap flat axis (an end of either) and curved one (a
    /// side of either, rim against rim) against another cylinder.
    fn pair_axes(&self, other: &Cylinder) -> [Axis<Pair>; 2] {
        let (a1, a2) = (self.axes[2], other.axes[2]);
        let overlap = |n: DVec3| other.reach(n) + self.reach(-n);
        // The wider's ends first, a tie keeping them: an end on an end is
        // the narrower's square on the wider's end.
        let theirs = [1.0, -1.0].map(|side| (Pair::TheirEnd(side), side * a2));
        let mine = [1.0, -1.0].map(|side| (Pair::MyEnd(side), -side * a1));
        let ends = if other.radius >= self.radius { [theirs, mine] } else { [mine, theirs] };
        let mut flat = (f64::INFINITY, Pair::TheirEnd(1.0), a2);
        for (which, n) in ends.into_iter().flatten() {
            let o = overlap(n);
            if o < flat.0 {
                flat = (o, which, n);
            }
        }
        // The sides: square to both axes, toward the other's axis, and the
        // least round each.
        let crossed = a1.cross(a2);
        let mut both = Vec::new();
        if crossed.length() > PARALLEL {
            both.extend([crossed.normalize(), -crossed.normalize()]);
        }
        let toward = |from: &Cylinder, to: DVec3| {
            let (u, rho) = from.across(to);
            (rho > ON_AXIS * from.radius).then_some(u)
        };
        let mine_exact: Vec<DVec3> = both.iter().copied().chain(toward(self, other.center)).collect();
        let theirs_exact: Vec<DVec3> = both.iter().copied().chain(toward(other, self.center)).collect();
        let (o1, u1) = self.least_across(|u| overlap(-u), &mine_exact);
        let (o2, u2) = other.least_across(overlap, &theirs_exact);
        let mut curved = if o1 <= o2 {
            (o1, Pair::MySide(u1), -u1)
        } else {
            (o2, Pair::TheirSide(u2), u2)
        };
        // Rim against rim: off the ends' and the sides' directions, so a
        // search over all directions, from the best of those and from the
        // best few of a lattice of directions (an end's direction is a
        // kink a search can stall on).
        let best = if curved.0 < flat.0 { curved } else { flat };
        // Only rims within the least overlap of each other can touch
        // closer (the two rim points on the normal lie that far apart);
        // and apart along an end or a side, no direction makes them touch.
        let reach = |e1: DVec3, e2: DVec3| (e1 - e2).length() - self.radius - other.radius <= best.0;
        let near = [-1.0, 1.0].iter().any(|s1| [-1.0, 1.0].iter().any(|s2| reach(self.end(*s1).0, other.end(*s2).0)));
        if best.0 < 0.0 || !near {
            return [flat, curved];
        }
        let mut starts: Vec<(f64, DVec3)> = lattice().iter().map(|n| (overlap(*n), *n)).collect();
        starts.sort_by(|a, b| a.0.total_cmp(&b.0));
        starts.truncate(LATTICE_STARTS);
        let (n, o) = std::iter::once(best.2)
            .chain(starts.into_iter().map(|(_, n)| n))
            .map(|n| least_on_sphere(&overlap, n))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .expect("a start");
        if o < best.0 - RIM_GAIN * (self.radius + other.radius) {
            curved = (o, Pair::Rims, n);
        }
        [flat, curved]
    }
}

/// How many candidates a cylinder gives against a convex polyhedron: an
/// end clipped against its widest face, or its face clipped against an
/// end's polygon, has at most this many corners.
pub(super) fn polytope_slots(p: &Posed) -> usize {
    p.widest() + DISC_SIDES
}

/// The flat axis, unless the curved one overlaps clearly less
/// ([`EDGE_BIAS`]).
fn choose<T>(flat: Axis<T>, curved: Axis<T>) -> Axis<T> {
    if curved.0 < EDGE_BIAS * flat.0 {
        curved
    } else {
        flat
    }
}

/// The edge of the polyhedron nearest the cylinder's axis toward `u`: the
/// edge itself, or of a corner's edges the one whose other end comes
/// nearest; its two corners.
fn nearest_edge(p: &Posed, center: DVec3, u: DVec3, nearest: Nearest) -> (usize, usize) {
    let vertices = p.vertices();
    let edges: Vec<[usize; 2]> = p.edges().map(|(ends, _)| ends).collect();
    let [i0, i1] = match nearest {
        Nearest::Edge(j) => edges[j],
        Nearest::Corner(i) => {
            let other = |e: &[usize; 2]| if e[0] == i { e[1] } else { e[0] };
            *edges
                .iter()
                .filter(|e| e.contains(&i))
                .min_by(|a, b| {
                    let along = |e: &&[usize; 2]| u.dot(vertices[other(e)] - center);
                    along(a).total_cmp(&along(b))
                })
                .expect("a corner has edges")
        }
    };
    (i0, i1)
}

/// The end of `reference` at `side` against `incident`: the incident's end
/// facing it (its square) clipped against the end's polygon, or the
/// incident's side line facing it clipped to it. The normals are `push`
/// times the end's outward normal: +1 when they push the incident (the
/// first geometry), −1 the reference.
fn end_meets(reference: &Cylinder, side: f64, incident: &Cylinder, push: f64, out: &mut Vec<Candidate>) {
    let (end, m) = reference.end(side);
    let plane = m.dot(end);
    let disc = reference.disc();
    let along = incident.axes[2].dot(m);
    let squares = incident.squares(m);
    if along.abs() >= FACING {
        let mut polygon = squares[usize::from(along < 0.0)].to_vec();
        for (o, d) in &disc {
            polygon = clip(&polygon, *o, *d);
        }
        let unit = (0.5 * incident.radius * incident.radius).min(0.25 * PI * reference.radius * reference.radius);
        for (x, share) in polygon.iter().zip(shares(&polygon, unit)) {
            out.push(at(*x, m, plane - m.dot(*x), push * m, share));
        }
    } else if let Some(ends) = clip_segment(squares[0][0], squares[1][0], &disc) {
        for x in ends {
            out.push(at(x, m, plane - m.dot(x), push * m, 1.0));
        }
    }
}

/// A candidate at the point `x` of one geometry, `depth` inside the other,
/// whose surface lies `depth` from it along `toward`: the force point is
/// the middle of the overlap.
fn at(x: DVec3, toward: DVec3, depth: f64, normal: DVec3, share: f64) -> Candidate {
    Candidate {
        point: x + toward * (0.5 * depth),
        normal,
        depth,
        share,
        beyond: 0.0,
    }
}

/// Each corner's share of a clipped polygon, as a convex polyhedron's
/// ([`super::convex::polytopes`]): half the two fan triangles from the
/// centroid it bounds, in units of `unit`.
fn shares(polygon: &[DVec3], unit: f64) -> Vec<f64> {
    let count = polygon.len();
    let centroid = polygon.iter().sum::<DVec3>() / count.max(1) as f64;
    let fan = |i: usize| 0.5 * (polygon[i] - centroid).cross(polygon[(i + 1) % count] - centroid).length();
    (0..count)
        .map(|i| 0.5 * (fan((i + count - 1) % count) + fan(i)) / unit)
        .collect()
}

/// The part of segment `a`..`b` inside every plane (`o·x ≤ offset`), if
/// any.
fn clip_segment(a: DVec3, b: DVec3, planes: &[(DVec3, f64)]) -> Option<[DVec3; 2]> {
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for (o, offset) in planes {
        let (fa, fb) = (o.dot(a) - offset, o.dot(b) - offset);
        if fa > 0.0 && fb > 0.0 {
            return None;
        }
        if fa > 0.0 {
            lo = lo.max(fa / (fa - fb));
        } else if fb > 0.0 {
            hi = hi.min(fa / (fa - fb));
        }
    }
    (lo <= hi).then(|| [a + lo * (b - a), a + hi * (b - a)])
}

/// The distance from `x` to the segment `a`..`b`.
fn segment_distance(x: DVec3, a: DVec3, b: DVec3) -> f64 {
    let ab = b - a;
    let t = ((x - a).dot(ab) / ab.length_squared().max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
    (x - (a + t * ab)).length()
}

/// [`LATTICE`] directions spread evenly over the sphere (a Fibonacci
/// lattice), made once.
fn lattice() -> &'static [DVec3] {
    static DIRECTIONS: std::sync::OnceLock<Vec<DVec3>> = std::sync::OnceLock::new();
    DIRECTIONS.get_or_init(|| {
        (0..LATTICE)
            .map(|k| {
                let z = 1.0 - (2 * k + 1) as f64 / LATTICE as f64;
                let r = (1.0 - z * z).sqrt();
                let t = k as f64 * PI * (3.0 - 5.0_f64.sqrt());
                DVec3::new(r * t.cos(), r * t.sin(), z)
            })
            .collect()
    })
}

/// The least of `f` on `[lo, hi]` by golden section, and where.
fn golden(f: &impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> (f64, f64) {
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..GOLDEN_STEPS {
        if f1 <= f2 {
            (hi, x2, f2) = (x2, x1, f1);
            x1 = hi - g * (hi - lo);
            f1 = f(x1);
        } else {
            (lo, x1, f1) = (x1, x2, f2);
            x2 = lo + g * (hi - lo);
            f2 = f(x2);
        }
    }
    if f1 <= f2 {
        (x1, f1)
    } else {
        (x2, f2)
    }
}

/// The least of `f` on `[lo, hi]`, and where: [`SAMPLES`] intervals'
/// ends, the least refined between its neighbours.
fn least_on(f: &impl Fn(f64) -> f64, lo: f64, hi: f64) -> (f64, f64) {
    let at = |k: usize| lo + (hi - lo) * k as f64 / SAMPLES as f64;
    let mut best = (0, f64::INFINITY);
    for k in 0..=SAMPLES {
        let v = f(at(k));
        if v < best.1 {
            best = (k, v);
        }
    }
    let (k, v) = best;
    let refined = golden(f, at(k.saturating_sub(1)), at((k + 1).min(SAMPLES)));
    if refined.1 < v {
        refined
    } else {
        (at(k), v)
    }
}

/// The least of `f` over unit directions near `start`, and where: a
/// compass search of eight headings, its turn doubled after a move (up to
/// [`FIRST_TURN`]) and halved after none (down to [`LAST_TURN`]), so it
/// runs along a valley instead of creeping, for at most [`COMPASS_MOVES`]
/// rounds.
fn least_on_sphere(f: &impl Fn(DVec3) -> f64, start: DVec3) -> (DVec3, f64) {
    let (mut n, mut best) = (start, f(start));
    let mut turn = FIRST_TURN;
    for _ in 0..COMPASS_MOVES {
        if turn <= LAST_TURN {
            break;
        }
        let e1 = n.any_orthonormal_vector();
        let e2 = n.cross(e1);
        let moved = (0..8).find_map(|k| {
            let (s, c) = (TAU * k as f64 / 8.0).sin_cos();
            let m = (n + turn * (c * e1 + s * e2)).normalize();
            let v = f(m);
            (v < best).then_some((m, v))
        });
        match moved {
            Some((m, v)) => {
                (n, best) = (m, v);
                turn = (2.0 * turn).min(FIRST_TURN);
            }
            None => turn *= 0.5,
        }
    }
    (n, best)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn upright() -> Cylinder {
        Cylinder {
            center: DVec3::ZERO,
            axes: [DVec3::X, DVec3::Y, DVec3::Z],
            radius: 0.5,
            half: 1.0,
        }
    }

    /// The nearest point of the side, an end, the rim, and from inside.
    #[test]
    fn a_point_meets_the_nearest_face() {
        let c = upright();
        for (x, distance, nearest, normal) in [
            (DVec3::new(0.8, 0.0, 0.2), 0.3, DVec3::new(0.5, 0.0, 0.2), DVec3::X),
            (DVec3::new(0.1, 0.2, 1.5), 0.5, DVec3::new(0.1, 0.2, 1.0), DVec3::Z),
            (DVec3::new(0.0, -0.8, -1.4), 0.5, DVec3::new(0.0, -0.5, -1.0), DVec3::new(0.0, -0.6, -0.8)),
            (DVec3::new(0.0, 0.45, 0.0), -0.05, DVec3::new(0.0, 0.5, 0.0), DVec3::Y),
            (DVec3::new(0.1, 0.0, -0.98), -0.02, DVec3::new(0.1, 0.0, -1.0), -DVec3::Z),
        ] {
            let (d, q, n) = c.surface(x);
            assert!((d - distance).abs() < 1e-15, "{x}: {d}");
            assert!((q - nearest).length() < 1e-15, "{x}: {q}");
            assert!((n - normal).length() < 1e-15, "{x}: {n}");
        }
    }

    /// Lying on a plane: the deepest rim point of each end, at the same
    /// depth; standing: the lower end's four, a quarter turn apart.
    #[test]
    fn a_plane_meets_the_rims() {
        let lying = Cylinder {
            center: DVec3::new(0.0, 0.0, 0.499),
            axes: [DVec3::X, DVec3::Z, -DVec3::Y],
            radius: 0.5,
            half: 1.0,
        };
        let points = lying.against_plane(DVec3::ZERO, DVec3::Z);
        assert_eq!(points.len(), 8);
        for c in [&points[0], &points[4]] {
            assert!((c.depth - 1e-3).abs() < 1e-15 && (c.point.z + 5e-4).abs() < 1e-12, "{:?}", c.point);
        }
        assert!(points.iter().filter(|c| c.depth > 0.0).count() == 2);
        let standing = Cylinder {
            center: DVec3::new(0.0, 0.0, 0.999),
            ..upright()
        };
        let points = standing.against_plane(DVec3::ZERO, DVec3::Z);
        let touching: Vec<&Candidate> = points.iter().filter(|c| c.depth > 0.0).collect();
        assert_eq!(touching.len(), 4);
        let centroid = touching.iter().fold(DVec3::ZERO, |s, c| s + c.point) / 4.0;
        assert!(centroid.truncate().length() < 1e-15, "{centroid}");
    }
    /// A deterministic stream of numbers in [0, 1).
    fn stream(seed: u64) -> impl FnMut() -> f64 {
        let mut state = seed;
        move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn turned(q: glam::DQuat, center: DVec3, radius: f64, half: f64) -> Cylinder {
        Cylinder {
            center,
            axes: [q * DVec3::X, q * DVec3::Y, q * DVec3::Z],
            radius,
            half,
        }
    }

    fn turn(rand: &mut impl FnMut() -> f64) -> glam::DQuat {
        glam::DQuat::from_euler(glam::EulerRot::XYZ, 6.0 * rand(), 6.0 * rand(), 6.0 * rand())
    }

    /// The force and couple about the origin of the candidates under a
    /// linear law of unit stiffness.
    fn resultant(candidates: &[Candidate]) -> (DVec3, DVec3) {
        candidates
            .iter()
            .filter(|c| c.depth > 0.0)
            .fold((DVec3::ZERO, DVec3::ZERO), |(f, m), c| {
                let force = c.share * c.depth * c.normal;
                (f + force, m + c.point.cross(force))
            })
    }

    fn carrying(candidates: &[Candidate]) -> Vec<&Candidate> {
        candidates.iter().filter(|c| c.depth > 0.0 && c.share > 0.0).collect()
    }

    /// On a face far larger than it, a cylinder meets the face as it meets
    /// the face's plane, in any pose: standing, tilted, lying.
    #[test]
    fn a_large_face_meets_it_as_its_plane() {
        let mut rand = stream(7);
        let slab = Posed::cuboid(DVec3::new(0.0, 0.0, -10.0), &[DVec3::X, DVec3::Y, DVec3::Z], DVec3::splat(10.0));
        let mut kinds = [0; 3];
        for k in 0..300 {
            let q = match k % 3 {
                // Upright, lying and anyhow.
                0 => glam::DQuat::from_rotation_x(1e-6 * (rand() - 0.5)),
                1 => glam::DQuat::from_rotation_x(std::f64::consts::FRAC_PI_2 + 1e-5 * (rand() - 0.5)),
                _ => turn(&mut rand),
            };
            let (radius, half) = (0.2 + 0.4 * rand(), 0.2 + 0.8 * rand());
            let mut c = turned(q, DVec3::ZERO, radius, half);
            c.center = DVec3::new(2.0 * rand() - 1.0, 2.0 * rand() - 1.0, c.reach(-DVec3::Z) - 1e-4 * radius);
            let plane = c.against_plane(DVec3::ZERO, DVec3::Z);
            let face = c.against_polytope(&slab);
            assert_eq!(face.len(), polytope_slots(&slab));
            let (fp, mp) = resultant(&plane);
            let (ff, mf) = resultant(&face);
            assert!((fp - ff).length() < 1e-13 && (mp - mf).length() < 1e-12, "{k}: {fp} {ff}, {mp} {mf}");
            kinds[carrying(&face).len().min(4) / 2] += 1;
        }
        // One point (a tilted rim), two (lying) and four (upright) all met.
        assert!(kinds.iter().all(|&n| n > 20), "{kinds:?}");
    }

    /// The least overlap over every direction, brute force: a lattice of
    /// directions, the best few searched from.
    fn least_overall(f: &impl Fn(DVec3) -> f64) -> f64 {
        let count = 1500;
        let mut values: Vec<(f64, DVec3)> = (0..count)
            .map(|k| {
                let z = 1.0 - (2 * k + 1) as f64 / count as f64;
                let r = (1.0 - z * z).sqrt();
                let t = k as f64 * PI * (3.0 - 5.0_f64.sqrt());
                let n = DVec3::new(r * t.cos(), r * t.sin(), z);
                (f(n), n)
            })
            .collect();
        values.sort_by(|a, b| a.0.total_cmp(&b.0));
        values[..12].iter().map(|(_, n)| least_on_sphere(f, *n).1).fold(f64::INFINITY, f64::min)
    }

    /// The axes' least overlap is the least over every direction (the
    /// penetration depth), against boxes and against cylinders, in poses
    /// that touch face to face, edge to side, rim to edge and rim to rim:
    /// it is the overlap along its own normal (so no less than the least),
    /// and no direction of the brute-force search overlaps less.
    #[test]
    fn the_least_axis_is_the_least_overlap_over_all_directions() {
        let mut rand = stream(11);
        // From a separation `far` along `toward` (apart) in to where the
        // overlap `depth_at` first turns positive, then `press` further.
        let touch = |depth_at: &dyn Fn(f64) -> f64, far: f64, press: f64| {
            let (mut near, mut far) = (0.0, far);
            for _ in 0..60 {
                let mid = 0.5 * (near + far);
                if depth_at(mid) > 0.0 {
                    near = mid;
                } else {
                    far = mid;
                }
            }
            far - press
        };
        let poses = if cfg!(debug_assertions) { 40 } else { 200 };
        let mut kinds = [0; 4];
        for _ in 0..poses {
            let c = turned(turn(&mut rand), DVec3::ZERO, 0.1 + 0.4 * rand(), 0.05 + 0.5 * rand());
            let half = DVec3::new(0.1 + 0.4 * rand(), 0.1 + 0.4 * rand(), 0.1 + 0.4 * rand());
            let (q, toward) = (turn(&mut rand), DVec3::new(rand() - 0.5, rand() - 0.5, rand() - 0.5).normalize());
            let axes = [q * DVec3::X, q * DVec3::Y, q * DVec3::Z];
            let reach_box = |n: DVec3, center: DVec3| {
                center.dot(n) + axes.iter().zip(half.to_array()).map(|(a, h)| h * a.dot(n).abs()).sum::<f64>()
            };
            let least = |s: f64| {
                let [flat, curved] = c.polytope_axes(&Posed::cuboid(toward * s, &axes, half));
                flat.0.min(curved.0)
            };
            let s = touch(&least, c.reach(toward) + reach_box(-toward, DVec3::ZERO), 0.01 * (0.1 + rand()));
            let center = toward * s;
            let p = Posed::cuboid(center, &axes, half);
            let found = c.polytope_axes(&p);
            for (overlap, _, n) in found {
                assert!((reach_box(n, center) + c.reach(-n) - overlap).abs() < 1e-12, "box: an overlap along its normal");
            }
            let truth = least_overall(&|n: DVec3| reach_box(n, center) + c.reach(-n));
            let (least, axis, _) = choose(found[0], found[1]);
            assert!(found[0].0.min(found[1].0) < truth + 1e-9, "box: found {least}, brute force {truth}");
            kinds[match axis {
                Solid::Face(_) => 0,
                Solid::End(_) => 1,
                Solid::Side(..) => 2,
                Solid::Rim => 3,
            }] += 1;
        }
        assert!(kinds.iter().all(|&n| n * 40 > poses), "box axes met: {kinds:?}");
        let mut kinds = [0; 3];
        for _ in 0..poses {
            let a = turned(turn(&mut rand), DVec3::ZERO, 0.1 + 0.4 * rand(), 0.02 + 0.5 * rand());
            let b0 = turned(turn(&mut rand), DVec3::ZERO, 0.1 + 0.4 * rand(), 0.02 + 0.5 * rand());
            let toward = DVec3::new(rand() - 0.5, rand() - 0.5, rand() - 0.5).normalize();
            let placed = |s: f64| Cylinder {
                center: toward * s,
                axes: b0.axes,
                ..b0
            };
            let least = |s: f64| {
                let [flat, curved] = a.pair_axes(&placed(s));
                flat.0.min(curved.0)
            };
            let b = placed(touch(&least, a.reach(toward) + b0.reach(-toward), 0.01 * (0.1 + rand())));
            let found = a.pair_axes(&b);
            for (overlap, _, n) in found {
                assert!((b.reach(n) + a.reach(-n) - overlap).abs() < 1e-12, "pair: an overlap along its normal");
            }
            let truth = least_overall(&|n: DVec3| b.reach(n) + a.reach(-n));
            assert!(found[0].0.min(found[1].0) < truth + 1e-9, "pair: found {}, brute force {truth}", found[0].0.min(found[1].0));
            kinds[match choose(found[0], found[1]).1 {
                Pair::TheirEnd(_) | Pair::MyEnd(_) => 0,
                Pair::MySide(_) | Pair::TheirSide(_) => 1,
                Pair::Rims => 2,
            }] += 1;
        }
        assert!(kinds.iter().all(|&n| n * 40 > poses), "pair axes met: {kinds:?}");
    }

    /// A box lying across a lying cylinder rests on the line where the two
    /// meet: its two ends, each the full law.
    #[test]
    fn a_box_on_a_lying_cylinder_rests_on_a_line() {
        let roller = Cylinder {
            center: DVec3::ZERO,
            axes: [DVec3::Y, DVec3::Z, DVec3::X],
            radius: 0.5,
            half: 1.0,
        };
        let depth = 1e-3;
        let top = Posed::cuboid(DVec3::new(0.3, 0.0, 0.7 - depth), &[DVec3::X, DVec3::Y, DVec3::Z], DVec3::new(0.5, 0.4, 0.2));
        let touching = roller.against_polytope(&top);
        let touching = carrying(&touching);
        assert_eq!(touching.len(), 2);
        for (c, x) in touching.iter().zip([-0.2, 0.8]) {
            assert!((c.depth - depth).abs() < 1e-15 && c.share == 1.0);
            assert!((c.normal + DVec3::Z).length() < 1e-15, "{}", c.normal);
            assert!((c.point - DVec3::new(x, 0.0, 0.5 - 0.5 * depth)).length() < 1e-12, "{}", c.point);
        }
    }

    /// A lying cylinder on a beam across it rests on the beam's two top
    /// edges; on a step's edge along it, on the edge within its length,
    /// pushed straight away from the edge.
    #[test]
    fn a_lying_cylinder_on_a_beam_and_on_a_step() {
        let depth = 1e-3;
        let lying = |center: DVec3| Cylinder {
            center,
            axes: [DVec3::Z, DVec3::X, DVec3::Y],
            radius: 0.5,
            half: 1.0,
        };
        let beam = Posed::cuboid(DVec3::new(0.0, 0.0, -0.1), &[DVec3::X, DVec3::Y, DVec3::Z], DVec3::new(2.0, 0.1, 0.1));
        let on_beam = lying(DVec3::new(0.0, 0.0, 0.5 - depth)).against_polytope(&beam);
        let on_beam = carrying(&on_beam);
        assert_eq!(on_beam.len(), 2);
        for (c, y) in on_beam.iter().zip([-0.1, 0.1]) {
            assert!((c.depth - depth).abs() < 1e-15 && (c.normal - DVec3::Z).length() < 1e-15);
            assert!((c.point.y - y).abs() < 1e-15, "{}", c.point);
        }
        let step = Posed::cuboid(DVec3::new(-1.0, 0.0, -1.0), &[DVec3::X, DVec3::Y, DVec3::Z], DVec3::new(1.0, 3.0, 1.0));
        let away = DVec3::new(0.6, 0.0, 0.8);
        let on_step = lying(away * (0.5 - depth)).against_polytope(&step);
        let mut on_step = carrying(&on_step);
        on_step.sort_by(|a, b| a.point.y.total_cmp(&b.point.y));
        assert_eq!(on_step.len(), 2, "the edge's ends within the length; its middle carries nothing beyond them");
        for (c, y) in on_step.iter().zip([-1.0, 1.0]) {
            assert!((c.depth - depth).abs() < 1e-14 && (c.normal - away).length() < 1e-14, "{} {}", c.depth, c.normal);
            // The middle of the overlap: inside the step, below its edge.
            assert!((c.point - DVec3::new(0.0, y, 0.0) + 0.5 * depth * away).length() < 1e-14, "{}", c.point);
        }
    }

    /// Two lying cylinders crossed meet at one point, at the depth their
    /// radii and axes give, whatever either's turn about its axis; parallel,
    /// along the line their lengths share.
    #[test]
    fn crossed_and_parallel_cylinders() {
        let (r1, r2, depth) = (0.3, 0.2, 1e-3);
        for (t1, t2) in [(0.0, 0.0), (0.3, 1.1), (PI / 64.0, 0.5 * PI / 64.0), (2.0, -0.7)] {
            let below = turned(glam::DQuat::from_rotation_y(0.5 * PI) * glam::DQuat::from_rotation_z(t1), DVec3::ZERO, r1, 1.0);
            let above = turned(
                glam::DQuat::from_rotation_x(-0.5 * PI) * glam::DQuat::from_rotation_z(t2),
                DVec3::new(0.1, -0.2, r1 + r2 - depth),
                r2,
                0.8,
            );
            let candidates = above.against_cylinder(&below);
            assert_eq!(candidates.len(), PAIR_SLOTS);
            let touching = carrying(&candidates);
            assert_eq!(touching.len(), 1, "turns {t1} {t2}");
            let c = touching[0];
            assert!((c.depth - depth).abs() < 1e-14 && (c.normal - DVec3::Z).length() < 1e-14, "{} {}", c.depth, c.normal);
            assert!((c.point - DVec3::new(0.1, 0.0, r1 - 0.5 * depth)).length() < 1e-13, "{}", c.point);
        }
        let along_x = glam::DQuat::from_rotation_y(0.5 * PI);
        let one = turned(along_x, DVec3::ZERO, r1, 1.0);
        let other = turned(along_x * glam::DQuat::from_rotation_z(0.4), DVec3::new(0.5, r1 + r2 - depth, 0.0), r2, 1.0);
        let candidates = other.against_cylinder(&one);
        let touching = carrying(&candidates);
        assert_eq!(touching.len(), 2);
        for (c, x) in touching.iter().zip([-0.5, 1.0]) {
            assert!((c.depth - depth).abs() < 1e-14 && (c.normal - DVec3::Y).length() < 1e-14);
            assert!((c.point.x - x).abs() < 1e-14, "{}", c.point);
        }
    }

    /// A disc on a wider or an equal disc rests on its four rim points at
    /// the full law, whatever its turn; on a narrower one, on the narrower
    /// one's four.
    #[test]
    fn discs_stack_on_four_points() {
        let depth = 1e-4;
        for (upper, lower, turn) in [(0.3, 0.5, 0.0), (0.3, 0.5, 0.7), (0.5, 0.5, 0.0), (0.5, 0.5, 0.4), (0.5, 0.3, 0.2)] {
            let base = Cylinder {
                center: DVec3::ZERO,
                radius: lower,
                ..upright()
            };
            let base = Cylinder { half: 0.05, ..base };
            let top = turned(glam::DQuat::from_rotation_z(turn), DVec3::new(0.0, 0.0, 0.1 - depth), upper, 0.05);
            let candidates = top.against_cylinder(&base);
            let touching = carrying(&candidates);
            assert_eq!(touching.len(), 4, "{upper} on {lower}, turned {turn}");
            let total: f64 = touching.iter().map(|c| c.share).sum();
            assert!((total - 4.0).abs() < 1e-12, "{total}");
            for c in &touching {
                assert!((c.depth - depth).abs() < 1e-15 && (c.normal - DVec3::Z).length() < 1e-15);
            }
        }
    }
}
