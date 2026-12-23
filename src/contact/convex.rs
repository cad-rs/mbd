//! Convex polyhedra ([`super::ContactGeometry::Convex`]): the hull of a
//! point set, and its contacts with the other geometries.
//!
//! The hull is built once per point set ([`Hull::shared`], quickhull): its
//! corners, its faces as planar polygons — the triangles of one flat face
//! merged, so a box's hull has six square faces — and its edges with the
//! two faces that meet at each. Against a plane it rests on its corners. A
//! point, a sphere or a capsule meets it at its closest point (from
//! inside, through the nearest face), as a box. A box or another convex
//! polyhedron meets it by the separating-axis test between convex
//! polyhedra (Gregorius, GDC 2013): each side's face normals, and the edge
//! pairs whose arcs on the Gauss map cross (the only edge axes that can
//! separate). The least overlap is the contact normal, a face's taken over
//! an edge pair's unless the edge pair's is clearly smaller
//! ([`super::EDGE_BIAS`]). On a face axis the other side's most opposed
//! face is clipped against the reference face, each corner carrying its
//! share of the overlap's area; on an edge pair one point between the
//! edges. Two boxes this way give what [`super::box_box`] gives, which
//! stays their own (its fifteen axes in closed form).

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use glam::DVec3;

use super::{closest_parameters, corners, Candidate, EDGE_BIAS, FLAT_TOL};

/// Points within this distance of a plane, relative to the size of the
/// point set, lie in it: the hull keeps only points beyond it, and merges
/// the triangles of one flat face into one polygon.
const PLANE_TOL: f64 = 1.0e-10;

/// An edge pair whose directions' sine is below this has no axis of its
/// own: a face axis covers parallel edges (as two boxes' edges).
const PARALLEL_EDGES: f64 = 1.0e-6;

/// Golden-section steps for the deepest point of a capsule's axis: the
/// bracket shrinks below rounding.
const GOLDEN_STEPS: usize = 80;

/// Bisections for the ends of a flat bottom.
const BISECTIONS: usize = 60;

const FLAT: &str = "a convex geometry needs at least four finite points not in one plane";

thread_local! {
    /// The hulls built last on this thread, most recent last: a run's
    /// force evaluations place the same few point sets over and over.
    static BUILT: RefCell<Vec<(Vec<DVec3>, Rc<Hull>)>> = const { RefCell::new(Vec::new()) };
}

/// How many hulls [`BUILT`] keeps.
const KEPT: usize = 8;

/// A convex polyhedron, in its own frame.
pub(crate) struct Hull {
    /// Its corners, in the order of the points they came from.
    vertices: Vec<DVec3>,
    faces: Vec<Face>,
    edges: Vec<Edge>,
    /// The most corners a face has.
    widest: usize,
    /// A point inside: the mean of the corners.
    inside: DVec3,
}

/// A face: a convex planar polygon.
struct Face {
    /// Its corners (indices into [`Hull::vertices`]), anticlockwise seen
    /// from outside.
    corners: Vec<usize>,
    /// The outward unit normal.
    normal: DVec3,
    /// The plane `normal·x = offset`.
    offset: f64,
    area: f64,
}

/// An edge and the two faces that meet there.
struct Edge {
    ends: [usize; 2],
    faces: [usize; 2],
}

/// A triangle of the hull under construction.
struct Triangle {
    corners: [usize; 3],
    normal: DVec3,
    offset: f64,
    /// The points beyond it not yet taken in.
    outside: Vec<usize>,
    alive: bool,
}

impl Triangle {
    fn new(points: &[DVec3], corners: [usize; 3]) -> Self {
        let (normal, offset) = plane(points, corners);
        Self {
            corners,
            normal,
            offset,
            outside: Vec::new(),
            alive: true,
        }
    }

    fn height(&self, p: DVec3) -> f64 {
        self.normal.dot(p) - self.offset
    }

    fn edges(&self) -> [(usize, usize); 3] {
        directed(self.corners)
    }
}

/// A triangle's directed edges, in turn.
fn directed([a, b, c]: [usize; 3]) -> [(usize, usize); 3] {
    [(a, b), (b, c), (c, a)]
}

/// The plane through three points, normal by the right-hand rule.
fn plane(points: &[DVec3], [a, b, c]: [usize; 3]) -> (DVec3, f64) {
    let (a, b, c) = (points[a], points[b], points[c]);
    let normal = (b - a).cross(c - a).normalize_or_zero();
    (normal, normal.dot(a))
}

/// The index of the point where `f` is largest (the first of a tie), and
/// the value there.
fn farthest(points: &[DVec3], f: impl Fn(DVec3) -> f64) -> (usize, f64) {
    let mut best = (0, f64::NEG_INFINITY);
    for (i, p) in points.iter().enumerate() {
        let v = f(*p);
        if v > best.1 {
            best = (i, v);
        }
    }
    best
}

/// The hull's triangles, outward by the right-hand rule (quickhull: from
/// a first tetrahedron, take in the farthest point beyond a face, replace
/// the faces it sees by a fan from the horizon, until no point is more
/// than `tol` beyond any face); `None` when the points lie in a plane or
/// the construction fails.
fn quickhull(points: &[DVec3], tol: f64) -> Option<Vec<[usize; 3]>> {
    let i0 = farthest(points, |p| -p.x).0;
    let (i1, d1) = farthest(points, |p| (p - points[i0]).length());
    if d1 <= tol {
        return None;
    }
    let axis = (points[i1] - points[i0]) / d1;
    let (i2, d2) = farthest(points, |p| {
        let r = p - points[i0];
        (r - axis * r.dot(axis)).length()
    });
    if d2 <= tol {
        return None;
    }
    let up = axis.cross(points[i2] - points[i0]).normalize();
    let (i3, d3) = farthest(points, |p| (p - points[i0]).dot(up).abs());
    if d3 <= tol {
        return None;
    }
    let simplex = [i0, i1, i2, i3];
    let middle = simplex.iter().fold(DVec3::ZERO, |sum, &i| sum + points[i]) / 4.0;
    let mut triangles: Vec<Triangle> = Vec::new();
    // Directed edge → the live triangle that has it.
    let mut owner: HashMap<(usize, usize), usize> = HashMap::new();
    fn add(triangles: &mut Vec<Triangle>, owner: &mut HashMap<(usize, usize), usize>, t: Triangle) -> Option<()> {
        for e in t.edges() {
            if owner.insert(e, triangles.len()).is_some() {
                return None;
            }
        }
        triangles.push(t);
        Some(())
    }
    for skip in 0..4 {
        let rest: Vec<usize> = (0..4).filter(|&k| k != skip).map(|k| simplex[k]).collect();
        let mut t = Triangle::new(points, [rest[0], rest[1], rest[2]]);
        if t.height(middle) > 0.0 {
            t = Triangle::new(points, [rest[0], rest[2], rest[1]]);
        }
        add(&mut triangles, &mut owner, t)?;
    }
    for (i, p) in points.iter().enumerate() {
        if simplex.contains(&i) {
            continue;
        }
        if let Some(t) = triangles.iter_mut().find(|t| t.height(*p) > tol) {
            t.outside.push(i);
        }
    }
    while let Some(f) = triangles.iter().position(|t| t.alive && !t.outside.is_empty()) {
        let eye = {
            let t = &triangles[f];
            let mut best = (t.outside[0], f64::NEG_INFINITY);
            for &i in &t.outside {
                let h = t.height(points[i]);
                if h > best.1 {
                    best = (i, h);
                }
            }
            best.0
        };
        let p = points[eye];
        // The faces the eye sees, grown from `f` across edges; the edges
        // between a seen face and an unseen one are the horizon.
        let mut seen = vec![0u8; triangles.len()]; // 0 unknown, 1 seen, 2 not
        seen[f] = 1;
        let mut visible = vec![f];
        let mut horizon = Vec::new();
        let mut k = 0;
        while k < visible.len() {
            let g = visible[k];
            k += 1;
            for (a, b) in triangles[g].edges() {
                let h = *owner.get(&(b, a))?;
                if seen[h] == 0 {
                    seen[h] = if triangles[h].height(p) > tol { 1 } else { 2 };
                    if seen[h] == 1 {
                        visible.push(h);
                    }
                }
                if seen[h] == 2 {
                    horizon.push((a, b));
                }
            }
        }
        let mut orphans = Vec::new();
        for &g in &visible {
            triangles[g].alive = false;
            for e in triangles[g].edges() {
                owner.remove(&e);
            }
            orphans.extend(triangles[g].outside.drain(..).filter(|&i| i != eye));
        }
        let fresh = triangles.len();
        for (a, b) in horizon {
            add(&mut triangles, &mut owner, Triangle::new(points, [a, b, eye]))?;
        }
        for i in orphans {
            if let Some(t) = triangles[fresh..].iter_mut().find(|t| t.height(points[i]) > tol) {
                t.outside.push(i);
            }
        }
    }
    Some(triangles.iter().filter(|t| t.alive).map(|t| t.corners).collect())
}

impl Hull {
    /// The hull of `points`, or what is wrong with them.
    pub(crate) fn new(points: &[DVec3]) -> Result<Self, &'static str> {
        if points.len() < 4 || !points.iter().all(|p| p.is_finite()) {
            return Err(FLAT);
        }
        let (lo, hi) = points
            .iter()
            .fold((points[0], points[0]), |(lo, hi), p| (lo.min(*p), hi.max(*p)));
        let tol = PLANE_TOL * (hi - lo).length();
        let triangles = quickhull(points, tol).ok_or(FLAT)?;
        Self::from_triangles(points, &triangles, tol)
            .ok_or("the convex hull of these points could not be built: give the hull's corners")
    }

    /// The hull of `points` built once for a run of force evaluations, as
    /// [`crate::cam::Outline::shared`].
    pub(crate) fn shared(points: &[DVec3]) -> Result<Rc<Self>, &'static str> {
        if let Some(hull) = BUILT.with_borrow(|built| {
            built.iter().find(|(p, _)| p.as_slice() == points).map(|(_, h)| h.clone())
        }) {
            return Ok(hull);
        }
        let hull = Rc::new(Self::new(points)?);
        BUILT.with_borrow_mut(|built| {
            if built.len() == KEPT {
                built.remove(0);
            }
            built.push((points.to_vec(), hull.clone()));
        });
        Ok(hull)
    }

    /// A box of half-extents `half` about the origin, along the axes.
    fn cuboid(half: DVec3) -> Rc<Self> {
        Self::shared(&corners(DVec3::ZERO, &[DVec3::X, DVec3::Y, DVec3::Z], half)).expect("a valid box")
    }

    /// The faces and edges of the hull triangulated by `triangles`: the
    /// triangles of one plane merged into one polygon, corners on a
    /// straight run dropped.
    fn from_triangles(points: &[DVec3], triangles: &[[usize; 3]], tol: f64) -> Option<Self> {
        let mut owner: HashMap<(usize, usize), usize> = HashMap::new();
        for (t, c) in triangles.iter().enumerate() {
            for e in directed(*c) {
                owner.insert(e, t);
            }
        }
        let planes: Vec<(DVec3, f64)> = triangles.iter().map(|c| plane(points, *c)).collect();
        // Neighbours in one plane join one face (union–find).
        let mut group: Vec<usize> = (0..triangles.len()).collect();
        fn root(group: &mut [usize], mut i: usize) -> usize {
            while group[i] != i {
                group[i] = group[group[i]];
                i = group[i];
            }
            i
        }
        for (t, c) in triangles.iter().enumerate() {
            let (n, d) = planes[t];
            for (a, b) in directed(*c) {
                let u = *owner.get(&(b, a))?;
                let flat = triangles[u].iter().all(|&i| (n.dot(points[i]) - d).abs() <= tol);
                if flat && n.dot(planes[u].0) > 0.0 {
                    let (a, b) = (root(&mut group, t), root(&mut group, u));
                    group[a.max(b)] = a.min(b);
                }
            }
        }
        // Each face's boundary: its triangles' edges whose other side is
        // another face, chained into one loop.
        let mut loops: Vec<Vec<usize>> = Vec::new();
        let mut face_of = vec![usize::MAX; triangles.len()];
        for t in 0..triangles.len() {
            let r = root(&mut group, t);
            if face_of[r] == usize::MAX {
                face_of[r] = loops.len();
                loops.push(Vec::new());
            }
            face_of[t] = face_of[r];
        }
        for (f, boundary) in loops.iter_mut().enumerate() {
            let mut next: HashMap<usize, usize> = HashMap::new();
            let mut start = usize::MAX;
            for (c, _) in triangles.iter().zip(&face_of).filter(|(_, g)| **g == f) {
                for (a, b) in directed(*c) {
                    if face_of[*owner.get(&(b, a))?] != f {
                        if next.insert(a, b).is_some() {
                            return None;
                        }
                        start = start.min(a);
                    }
                }
            }
            let mut v = start;
            loop {
                boundary.push(v);
                v = *next.get(&v)?;
                if v == start {
                    break;
                }
                if boundary.len() > next.len() {
                    return None;
                }
            }
            if boundary.len() != next.len() {
                return None;
            }
        }
        // A corner on a straight run of every face it bounds is no corner
        // (a point on an edge, taken in before the edge's ends).
        let mut straight: HashMap<usize, bool> = HashMap::new();
        for l in &loops {
            let m = l.len();
            for k in 0..m {
                let (a, v, b) = (points[l[(k + m - 1) % m]], points[l[k]], points[l[(k + 1) % m]]);
                let run = b - a;
                let on = (v - a).cross(run).length() <= tol * run.length();
                *straight.entry(l[k]).or_insert(true) &= on;
            }
        }
        for l in &mut loops {
            l.retain(|v| !straight[v]);
            if l.len() < 3 {
                return None;
            }
        }
        // The corners, in the order of the points they came from.
        let mut used: Vec<usize> = loops.iter().flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        let index: HashMap<usize, usize> = used.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let vertices: Vec<DVec3> = used.iter().map(|&i| points[i]).collect();
        let mut faces = Vec::with_capacity(loops.len());
        for l in &loops {
            let corners: Vec<usize> = l.iter().map(|i| index[i]).collect();
            let first = vertices[corners[0]];
            let m = corners.len();
            // Newell's normal: twice the area along the normal.
            let newell = (0..m).fold(DVec3::ZERO, |sum, k| {
                sum + (vertices[corners[k]] - first).cross(vertices[corners[(k + 1) % m]] - first)
            });
            let normal = newell.normalize_or_zero();
            if normal == DVec3::ZERO {
                return None;
            }
            let offset = corners.iter().map(|&c| normal.dot(vertices[c])).sum::<f64>() / m as f64;
            faces.push(Face {
                corners,
                normal,
                offset,
                area: 0.5 * newell.length(),
            });
        }
        let mut edges: Vec<Edge> = Vec::new();
        let mut edge_of: HashMap<(usize, usize), usize> = HashMap::new();
        for (f, face) in faces.iter().enumerate() {
            let m = face.corners.len();
            for k in 0..m {
                let (a, b) = (face.corners[k], face.corners[(k + 1) % m]);
                match edge_of.get(&(b, a)) {
                    Some(&e) if edges[e].faces[1] == usize::MAX => edges[e].faces[1] = f,
                    Some(_) => return None,
                    None => {
                        if edge_of.insert((a, b), edges.len()).is_some() {
                            return None;
                        }
                        edges.push(Edge {
                            ends: [a, b],
                            faces: [f, usize::MAX],
                        });
                    }
                }
            }
        }
        // Closed, and a sphere's topology (Euler: V − E + F = 2).
        if edges.iter().any(|e| e.faces[1] == usize::MAX) || vertices.len() + faces.len() != edges.len() + 2 {
            return None;
        }
        let widest = faces.iter().map(|f| f.corners.len()).max().unwrap_or(0);
        let inside = vertices.iter().fold(DVec3::ZERO, |sum, v| sum + *v) / vertices.len() as f64;
        Some(Self {
            vertices,
            faces,
            edges,
            widest,
            inside,
        })
    }
}

/// A hull placed in the world.
pub(crate) struct Posed {
    hull: Rc<Hull>,
    vertices: Vec<DVec3>,
    normals: Vec<DVec3>,
    offsets: Vec<f64>,
    inside: DVec3,
}

impl Posed {
    /// `hull` with its frame at `origin`, along `axes`.
    pub(crate) fn new(hull: Rc<Hull>, origin: DVec3, axes: &[DVec3; 3]) -> Self {
        let world = |v: DVec3| v.x * axes[0] + v.y * axes[1] + v.z * axes[2];
        let vertices = hull.vertices.iter().map(|v| origin + world(*v)).collect();
        let normals: Vec<DVec3> = hull.faces.iter().map(|f| world(f.normal)).collect();
        let offsets = hull
            .faces
            .iter()
            .zip(&normals)
            .map(|(f, n)| f.offset + n.dot(origin))
            .collect();
        let inside = origin + world(hull.inside);
        Self {
            hull,
            vertices,
            normals,
            offsets,
            inside,
        }
    }

    /// A box, as a convex polyhedron.
    pub(crate) fn cuboid(center: DVec3, axes: &[DVec3; 3], half: DVec3) -> Self {
        Self::new(Hull::cuboid(half), center, axes)
    }

    /// Its corners, in the world.
    pub(crate) fn vertices(&self) -> &[DVec3] {
        &self.vertices
    }

    /// How many faces it has.
    pub(super) fn face_count(&self) -> usize {
        self.normals.len()
    }

    /// Face `f`: its outward unit normal, its plane's offset (`n·x` on
    /// it), its corners (indices into [`Self::vertices`], anticlockwise
    /// seen from outside) and its area.
    pub(super) fn face(&self, f: usize) -> (DVec3, f64, &[usize], f64) {
        let face = &self.hull.faces[f];
        (self.normals[f], self.offsets[f], &face.corners, face.area)
    }

    /// Its edges: the two corners' indices and the two faces' that meet
    /// there.
    pub(super) fn edges(&self) -> impl Iterator<Item = ([usize; 2], [usize; 2])> + '_ {
        self.hull.edges.iter().map(|e| (e.ends, e.faces))
    }

    /// The most corners a face has.
    pub(super) fn widest(&self) -> usize {
        self.hull.widest
    }

    /// How many candidates it gives against a box or another convex
    /// polyhedron: the clipped face has at most as many corners as the two
    /// faces together.
    fn slots(&self, other: &Posed) -> usize {
        self.hull.widest + other.hull.widest
    }

    /// The point of face `f` closest to `x`.
    fn closest_on_face(&self, f: usize, x: DVec3) -> DVec3 {
        let n = self.normals[f];
        let p = x - (n.dot(x) - self.offsets[f]) * n;
        let corners = &self.hull.faces[f].corners;
        let m = corners.len();
        let side = |k: usize| (self.vertices[corners[k]], self.vertices[corners[(k + 1) % m]]);
        if (0..m).all(|k| {
            let (a, b) = side(k);
            (b - a).cross(p - a).dot(n) >= 0.0
        }) {
            return p;
        }
        let mut best = (f64::INFINITY, p);
        for k in 0..m {
            let (a, b) = side(k);
            let ab = b - a;
            let t = ((x - a).dot(ab) / ab.length_squared()).clamp(0.0, 1.0);
            let q = a + t * ab;
            let d = (x - q).length_squared();
            if d < best.0 {
                best = (d, q);
            }
        }
        best.1
    }

    /// The signed distance from `x` to the surface (negative inside), the
    /// surface point nearest `x`, and the unit normal from it toward `x`;
    /// from inside, through the face nearest `x`.
    pub(super) fn surface(&self, x: DVec3) -> (f64, DVec3, DVec3) {
        let (mut face, mut height) = (0, f64::NEG_INFINITY);
        for (f, (n, d)) in self.normals.iter().zip(&self.offsets).enumerate() {
            let h = n.dot(x) - d;
            if h > height {
                (face, height) = (f, h);
            }
        }
        if height <= 0.0 {
            let n = self.normals[face];
            return (height, x - height * n, n);
        }
        // Outside: the nearest point is on a face whose plane `x` is in
        // front of.
        let mut best = (f64::INFINITY, x);
        for (f, (n, d)) in self.normals.iter().zip(&self.offsets).enumerate() {
            if n.dot(x) - d <= 0.0 {
                continue;
            }
            let q = self.closest_on_face(f, x);
            let d2 = (x - q).length_squared();
            if d2 < best.0 {
                best = (d2, q);
            }
        }
        let distance = best.0.sqrt();
        (distance, best.1, (x - best.1) / distance)
    }
}

/// The parameter in `[0, 1]` of the point of segment `a`..`b` deepest in a
/// convex solid of signed distance `depth_of` (negative inside): the signed
/// distance is convex along the segment, so a golden-section search finds
/// its least value, and of a flat bottom (a segment parallel to a face) the
/// middle is taken, so the answer is deterministic — as a box's
/// [`super::deepest_on_segment`].
pub(super) fn deepest_along(a: DVec3, b: DVec3, depth_of: impl Fn(DVec3) -> f64) -> f64 {
    let f = |t: f64| depth_of(a + t * (b - a));
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut lo, mut hi) = (0.0, 1.0);
    let (mut x1, mut x2) = (1.0 - g, g);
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
    let (mut t, mut best) = if f1 <= f2 { (x1, f1) } else { (x2, f2) };
    for end in [0.0, 1.0] {
        let v = f(end);
        if v < best {
            (t, best) = (end, v);
        }
    }
    let floor = best + FLAT_TOL * (1.0 + (b - a).length());
    // A convex function is at most `floor` on an interval about `t`.
    let reach = |mut inside: f64, mut outside: f64| {
        if f(outside) <= floor {
            return outside;
        }
        for _ in 0..BISECTIONS {
            let mid = 0.5 * (inside + outside);
            if f(mid) <= floor {
                inside = mid;
            } else {
                outside = mid;
            }
        }
        inside
    };
    0.5 * (reach(t, 0.0) + reach(t, 1.0))
}

/// A sphere of `radius` at `center` against a convex solid whose
/// `surface` (signed distance, nearest surface point, unit normal toward
/// the centre — from inside, out through the nearest face) the centre has:
/// the force point is the middle of the overlap.
pub(super) fn sphere_against(center: DVec3, radius: f64, (distance, surface, normal): (f64, DVec3, DVec3)) -> Candidate {
    Candidate {
        point: 0.5 * ((center - normal * radius) + surface),
        normal,
        depth: radius - distance,
        share: 1.0,
        beyond: 0.0,
    }
}

/// A capsule (`a`..`b` swept by `radius`) against a convex solid of
/// `surface` ([`sphere_against`]): its two end spheres, and its axis's
/// deepest point, which carries only the penetration beyond the ends.
pub(super) fn capsule_against(a: DVec3, b: DVec3, radius: f64, surface: impl Fn(DVec3) -> (f64, DVec3, DVec3)) -> Vec<Candidate> {
    let ends = [sphere_against(a, radius, surface(a)), sphere_against(b, radius, surface(b))];
    let t = deepest_along(a, b, |x| surface(x).0);
    let at = a + t * (b - a);
    let mut middle = sphere_against(at, radius, surface(at));
    middle.beyond = ends[0].depth.max(ends[1].depth).max(0.0);
    middle.depth -= middle.beyond;
    let [first, second] = ends;
    vec![first, second, middle]
}

/// A sphere of `radius` at `center` against a convex polyhedron: as
/// against a box ([`super::sphere_box`]), the hull point nearest the
/// centre and the normal from it to the centre; a centre inside leaves
/// through the nearest face. The force point is the middle of the overlap.
pub(super) fn sphere_convex(center: DVec3, radius: f64, hull: &Posed) -> Candidate {
    sphere_against(center, radius, hull.surface(center))
}

/// A capsule against a convex polyhedron: as against a box
/// ([`super::capsule_box`]), its two end spheres and its axis's deepest
/// point, which carries only the penetration beyond the ends.
pub(super) fn capsule_convex(a: DVec3, b: DVec3, radius: f64, hull: &Posed) -> Vec<Candidate> {
    capsule_against(a, b, radius, |x| hull.surface(x))
}

/// Whether the arc `a`..`b` and the arc `c`..`d` of the unit sphere cross
/// (Gregorius): an edge of one polyhedron (normals `a`, `b` of its two
/// faces) and an edge of the other (its faces' normals negated, `c`, `d`)
/// bound a face of their Minkowski difference — the only edge pairs whose
/// common perpendicular can separate them.
fn minkowski_face(a: DVec3, b: DVec3, c: DVec3, d: DVec3) -> bool {
    let (bxa, dxc) = (b.cross(a), d.cross(c));
    let (cba, dba) = (c.dot(bxa), d.dot(bxa));
    let (adc, bdc) = (a.dot(dxc), b.dot(dxc));
    cba * dba < 0.0 && adc * bdc < 0.0 && cba * bdc > 0.0
}

/// Of `a`'s faces, the one `b` reaches least far beyond: its index and
/// `b`'s separation from it (negative when overlapping).
fn face_query(a: &Posed, b: &Posed) -> (f64, usize) {
    let mut best = (f64::NEG_INFINITY, 0);
    for (f, (n, d)) in a.normals.iter().zip(&a.offsets).enumerate() {
        let lowest = b.vertices.iter().fold(f64::INFINITY, |m, v| m.min(n.dot(*v)));
        if lowest - d > best.0 {
            best = (lowest - d, f);
        }
    }
    best
}

/// Of the edge pairs, the one along whose common perpendicular `b` is
/// farthest from `a`: the separation and the two edges' indices.
fn edge_query(a: &Posed, b: &Posed) -> Option<(f64, usize, usize)> {
    let mut best: Option<(f64, usize, usize)> = None;
    for (i, ea) in a.hull.edges.iter().enumerate() {
        let (na, nb) = (a.normals[ea.faces[0]], a.normals[ea.faces[1]]);
        let (p, q) = (a.vertices[ea.ends[0]], a.vertices[ea.ends[1]]);
        for (j, eb) in b.hull.edges.iter().enumerate() {
            if !minkowski_face(na, nb, -b.normals[eb.faces[0]], -b.normals[eb.faces[1]]) {
                continue;
            }
            let (r, s) = (b.vertices[eb.ends[0]], b.vertices[eb.ends[1]]);
            let (da, db) = (q - p, s - r);
            let axis = da.cross(db);
            let length = axis.length();
            if length < PARALLEL_EDGES * da.length() * db.length() {
                continue;
            }
            // Out of `a`, toward `b`.
            let mut l = axis / length;
            if l.dot(p - a.inside) < 0.0 {
                l = -l;
            }
            let separation = l.dot(r - p);
            if best.is_none_or(|(s0, _, _)| separation > s0) {
                best = Some((separation, i, j));
            }
        }
    }
    best
}

/// The part of the polygon on the side `x·normal ≤ offset`
/// (Sutherland–Hodgman).
pub(super) fn clip(polygon: &[DVec3], normal: DVec3, offset: f64) -> Vec<DVec3> {
    let mut out = Vec::with_capacity(polygon.len() + 1);
    for (k, &p) in polygon.iter().enumerate() {
        let q = polygon[(k + 1) % polygon.len()];
        let (dp, dq) = (p.dot(normal) - offset, q.dot(normal) - offset);
        if dp <= 0.0 {
            out.push(p);
        }
        if (dp < 0.0 && dq > 0.0) || (dp > 0.0 && dq < 0.0) {
            out.push(p + (q - p) * (dp / (dp - dq)));
        }
    }
    out
}

/// A convex polyhedron (`a`, the first geometry) against another (a box
/// as one): the separating-axis test of the module notes. The normal
/// points from `b` toward `a`. On a face axis, the corners of the other
/// side's most opposed face clipped against the reference face's sides,
/// each penetrating by its depth below the reference face and carrying
/// its share of the clipped face's area ([`super::ContactLoad::share`]);
/// on an edge pair, one point between the edges' closest points. Always
/// the same number of candidates ([`Posed::slots`]; the unused ones carry
/// nothing): the slots follow the clipped polygon, not a feature.
pub(super) fn polytopes(a: &Posed, b: &Posed) -> Vec<Candidate> {
    #[derive(Clone, Copy)]
    enum Axis {
        FaceA(usize),
        FaceB(usize),
        Edge(usize, usize),
    }
    let slots = a.slots(b);
    // Overlaps: positive when penetrating.
    let (sa, fa) = face_query(a, b);
    let (sb, fb) = face_query(b, a);
    let face = if -sb < -sa { (-sb, Axis::FaceB(fb)) } else { (-sa, Axis::FaceA(fa)) };
    let (depth, axis) = match edge_query(a, b) {
        Some((s, i, j)) if -s < EDGE_BIAS * face.0 => (-s, Axis::Edge(i, j)),
        _ => face,
    };
    let n = match axis {
        Axis::FaceA(f) => -a.normals[f],
        Axis::FaceB(f) => b.normals[f],
        Axis::Edge(i, j) => {
            let (ea, eb) = (&a.hull.edges[i], &b.hull.edges[j]);
            let da = a.vertices[ea.ends[1]] - a.vertices[ea.ends[0]];
            let db = b.vertices[eb.ends[1]] - b.vertices[eb.ends[0]];
            let l = da.cross(db).normalize();
            if l.dot(a.vertices[ea.ends[0]] - a.inside) < 0.0 {
                l
            } else {
                -l
            }
        }
    };
    let pad = |point: DVec3, depth: f64| Candidate {
        point,
        normal: n,
        depth,
        share: 1.0,
        beyond: 0.0,
    };
    let middle = 0.5 * (a.inside + b.inside);
    let mut out = Vec::with_capacity(slots);
    if depth < 0.0 {
        // Apart along this axis: nothing touches.
        out.resize_with(slots, || pad(middle, depth));
        return out;
    }
    match axis {
        Axis::Edge(i, j) => {
            let (ea, eb) = (&a.hull.edges[i], &b.hull.edges[j]);
            let (p, q) = (a.vertices[ea.ends[0]], a.vertices[ea.ends[1]]);
            let (r, s) = (b.vertices[eb.ends[0]], b.vertices[eb.ends[1]]);
            let (u, v) = closest_parameters(p, q, r, s);
            out.push(pad(0.5 * ((p + u * (q - p)) + (r + v * (s - r))), depth));
        }
        Axis::FaceA(f) | Axis::FaceB(f) => {
            let (reference, incident) = match axis {
                Axis::FaceA(_) => (a, b),
                _ => (b, a),
            };
            let (facing, offset) = (reference.normals[f], reference.offsets[f]);
            let mut m = 0;
            for g in 1..incident.normals.len() {
                if incident.normals[g].dot(facing) < incident.normals[m].dot(facing) {
                    m = g;
                }
            }
            let mut polygon: Vec<DVec3> = incident.hull.faces[m]
                .corners
                .iter()
                .map(|&c| incident.vertices[c])
                .collect();
            let sides = &reference.hull.faces[f].corners;
            for k in 0..sides.len() {
                let u = reference.vertices[sides[k]];
                let w = reference.vertices[sides[(k + 1) % sides.len()]];
                let outward = (w - u).cross(facing);
                polygon = clip(&polygon, outward, outward.dot(u));
            }
            polygon.truncate(slots);
            // Each corner's share of the clipped face, as two boxes'
            // ([`super::box_box`]): half the two fan triangles from the
            // centroid it bounds, in units of a corner's part of a full
            // face — of the two faces, the one with less area per corner.
            // A full face's corners carry 1 each, as its corners on a
            // plane.
            let count = polygon.len();
            let centroid = polygon.iter().fold(DVec3::ZERO, |sum, v| sum + *v) / count.max(1) as f64;
            let fan = |i: usize| 0.5 * (polygon[i] - centroid).cross(polygon[(i + 1) % count] - centroid).length();
            let per_corner = |p: &Posed, g: usize| p.hull.faces[g].area / p.hull.faces[g].corners.len() as f64;
            let unit = per_corner(reference, f).min(per_corner(incident, m));
            for (i, &v) in polygon.iter().enumerate() {
                let below = offset - v.dot(facing);
                let mut corner = pad(v + facing * (0.5 * below), below);
                corner.share = 0.5 * (fan((i + count - 1) % count) + fan(i)) / unit;
                out.push(corner);
            }
        }
    }
    out.resize_with(slots, || pad(middle, 0.0));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contact::box_box;
    use crate::contact::Cuboid;
    use glam::DQuat;

    fn cube_points() -> Vec<DVec3> {
        corners(DVec3::ZERO, &[DVec3::X, DVec3::Y, DVec3::Z], DVec3::new(0.3, 0.2, 0.1)).to_vec()
    }

    #[test]
    fn a_box_hull_has_six_square_faces() {
        let mut points = cube_points();
        // Inside, on faces, on edges and repeated: none is a corner.
        points.push(DVec3::ZERO);
        points.push(DVec3::new(0.3, 0.05, -0.02));
        points.push(DVec3::new(0.3, 0.2, 0.0));
        points.push(DVec3::new(0.0, -0.2, 0.1));
        points.push(points[3]);
        points.insert(0, DVec3::new(-0.3, 0.0, 0.1));
        let hull = Hull::new(&points).unwrap();
        assert_eq!(hull.vertices.len(), 8);
        assert_eq!(hull.faces.len(), 6);
        assert_eq!(hull.edges.len(), 12);
        assert!(hull.faces.iter().all(|f| f.corners.len() == 4));
        let area: f64 = hull.faces.iter().map(|f| f.area).sum();
        assert!((area - 2.0 * (0.6 * 0.4 + 0.6 * 0.2 + 0.4 * 0.2)).abs() < 1e-15);
        for f in &hull.faces {
            let along = f.normal.abs().max_element();
            assert_eq!(along, 1.0, "an axis normal: {:?}", f.normal);
            for &c in &f.corners {
                assert!((f.normal.dot(hull.vertices[c]) - f.offset).abs() < 1e-16);
            }
        }
    }

    #[test]
    fn a_prism_hull_has_its_two_caps() {
        let sides = 24;
        let mut points = Vec::new();
        for z in [-0.5, 0.5] {
            for k in 0..sides {
                let t = std::f64::consts::TAU * k as f64 / sides as f64;
                points.push(DVec3::new(t.cos(), t.sin(), z));
            }
        }
        let hull = Hull::new(&points).unwrap();
        assert_eq!(hull.vertices.len(), 2 * sides);
        assert_eq!(hull.faces.len(), sides + 2);
        assert_eq!(hull.widest, sides);
        assert_eq!(hull.edges.len(), 3 * sides);
    }

    #[test]
    fn points_on_a_sphere_are_all_corners() {
        // A Fibonacci lattice: no four in one plane.
        let count = 200;
        let points: Vec<DVec3> = (0..count)
            .map(|k| {
                let z = 1.0 - (2 * k + 1) as f64 / count as f64;
                let r = (1.0 - z * z).sqrt();
                let t = k as f64 * std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
                DVec3::new(r * t.cos(), r * t.sin(), z)
            })
            .collect();
        let hull = Hull::new(&points).unwrap();
        assert_eq!(hull.vertices.len(), count);
        assert_eq!(hull.faces.len(), 2 * count - 4);
        for f in &hull.faces {
            assert!(points.iter().all(|p| f.normal.dot(*p) - f.offset < 1e-12));
        }
    }

    #[test]
    fn flat_or_few_points_have_no_hull() {
        let square = [DVec3::ZERO, DVec3::X, DVec3::new(1.0, 1.0, 0.0), DVec3::Y, DVec3::new(0.5, 0.5, 0.0)];
        assert!(Hull::new(&square).is_err());
        assert!(Hull::new(&square[..3]).is_err());
        let mut nan = cube_points();
        nan[2].y = f64::NAN;
        assert!(Hull::new(&nan).is_err());
    }

    /// A box as a convex polyhedron meets a box as [`box_box`] does: the
    /// same depth, normal and contact set, over poses that touch face to
    /// face, edge to face and edge to edge.
    #[test]
    fn boxes_as_polyhedra_meet_as_boxes() {
        let mut seed = 12345_u64;
        let mut rand = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut edges, mut touching) = (0, 0);
        for _ in 0..400 {
            let half_a = DVec3::new(0.1 + 0.2 * rand(), 0.1 + 0.2 * rand(), 0.1 + 0.2 * rand());
            let half_b = DVec3::new(0.1 + 0.2 * rand(), 0.1 + 0.2 * rand(), 0.1 + 0.2 * rand());
            let turn = |r: &mut dyn FnMut() -> f64| {
                DQuat::from_euler(glam::EulerRot::XYZ, 6.0 * r(), 6.0 * r(), 6.0 * r())
            };
            let (qa, qb) = (turn(&mut rand), turn(&mut rand));
            let axes = |q: DQuat| [q * DVec3::X, q * DVec3::Y, q * DVec3::Z];
            let direction = DVec3::new(rand() - 0.5, rand() - 0.5, rand() - 0.5).normalize();
            // Bring them along `direction` to first touch (bisection on the
            // closed form's depth), then 2 mm on.
            let reach = |q: DQuat, h: DVec3| axes(q).iter().zip(h.to_array()).map(|(a, h)| h * a.dot(direction).abs()).sum::<f64>();
            let at = |s: f64| Cuboid {
                center: direction * s,
                axes: axes(qa),
                half: half_a,
            };
            let still = Cuboid {
                center: DVec3::ZERO,
                axes: axes(qb),
                half: half_b,
            };
            let depth_at = |s: f64| box_box(&at(s), &still).iter().map(|c| c.depth).fold(f64::NEG_INFINITY, f64::max);
            let (mut near, mut far) = (0.0, reach(qa, half_a) + reach(qb, half_b));
            for _ in 0..60 {
                let mid = 0.5 * (near + far);
                if depth_at(mid) > 0.0 {
                    near = mid;
                } else {
                    far = mid;
                }
            }
            let (ca, cb) = (direction * (far - 0.002), DVec3::ZERO);
            let a = Cuboid {
                center: ca,
                axes: axes(qa),
                half: half_a,
            };
            let b = Cuboid {
                center: cb,
                axes: axes(qb),
                half: half_b,
            };
            let closed = box_box(&a, &b);
            let general = polytopes(&Posed::cuboid(ca, &a.axes, half_a), &Posed::cuboid(cb, &b.axes, half_b));
            assert_eq!(general.len(), closed.len());
            let deepest = |c: &[Candidate]| c.iter().map(|c| c.depth).fold(f64::NEG_INFINITY, f64::max);
            if deepest(&closed) <= 0.0 {
                // Apart along some other axis: the two tests' separations
                // differ (only penetration is compared).
                assert!(deepest(&general) <= 0.0, "apart either way");
                continue;
            }
            touching += 1;
            assert!((deepest(&closed) - deepest(&general)).abs() < 1e-12, "depth {} vs {}", deepest(&closed), deepest(&general));
            assert!((closed[0].normal - general[0].normal).length() < 1e-12, "normal");
            let carrying = |c: &[Candidate]| {
                let mut v: Vec<(f64, f64)> = c
                    .iter()
                    .filter(|c| c.depth > 0.0 && c.share > 0.0)
                    .map(|c| (c.point.x + 3.0 * c.point.y + 7.0 * c.point.z, c.share))
                    .collect();
                v.sort_by(|x, y| x.0.total_cmp(&y.0));
                v
            };
            let (x, y) = (carrying(&closed), carrying(&general));
            // An edge pair is one point, the rest padding at depth 0.
            if closed.iter().filter(|c| c.depth != 0.0).count() == 1 {
                edges += 1;
            }
            assert_eq!(x.len(), y.len(), "contact points");
            for (p, q) in x.iter().zip(&y) {
                assert!((p.0 - q.0).abs() < 1e-12 && (p.1 - q.1).abs() < 1e-12, "{p:?} vs {q:?}");
            }
        }
        assert!(touching > 300 && edges > 20, "touching {touching}, edge pairs met {edges}");
    }

    #[test]
    fn a_point_meets_the_nearest_feature() {
        let posed = Posed::new(Rc::new(Hull::new(&cube_points()).unwrap()), DVec3::ZERO, &[DVec3::X, DVec3::Y, DVec3::Z]);
        // Beyond a corner, an edge and a face; inside, near +Y.
        let cases = [
            (DVec3::new(0.4, 0.3, 0.2), DVec3::new(0.3, 0.2, 0.1)),
            (DVec3::new(0.0, 0.3, 0.2), DVec3::new(0.0, 0.2, 0.1)),
            (DVec3::new(0.1, 0.1, 0.5), DVec3::new(0.1, 0.1, 0.1)),
            (DVec3::new(0.1, 0.18, 0.0), DVec3::new(0.1, 0.2, 0.0)),
        ];
        for (x, nearest) in cases {
            let (distance, surface, normal) = posed.surface(x);
            assert!((surface - nearest).length() < 1e-15, "{x}: {surface}");
            let expected = if distance > 0.0 { (x - nearest).length() } else { -(x - nearest).length() };
            assert!((distance - expected).abs() < 1e-15);
            assert!((normal.length() - 1.0).abs() < 1e-15);
        }
    }
}
