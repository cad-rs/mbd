//! Closed triangle meshes ([`super::ContactGeometry::Mesh`]): a part's
//! tessellation, convex or not, touching through its vertices — node
//! contact, as RecurDyn's and MotionSolve's node mode have it.
//!
//! **Where it touches.** Each vertex of the mesh is a contact point: its
//! penetration into the other geometry, pushed out along the other
//! geometry's normal. Two meshes press each other's vertices both ways,
//! each vertex carrying half. Between vertices nothing is sensed: a
//! sharp edge or a small sphere pressing into a large triangle's middle
//! passes through, so a mesh must be finer than the patches it touches
//! with (RecurDyn's and MotionSolve's guides ask the same).
//!
//! **The law is a pressure** (an elastic foundation): a vertex carries the
//! law over its area — a third of each triangle at it — projected onto
//! the contact normal, so a mesh's stiffness is per unit area, and a
//! finer mesh converges instead of growing stiffer. A flat face pressed
//! square carries exactly its area, however it is triangulated; the
//! triangles of a wall at right angles to the contact carry nothing.
//!
//! **Inside or out.** Against another mesh a vertex finds its nearest
//! point on the other's surface through a bounding-volume tree, and the
//! side from the angle-weighted pseudo-normal of the feature it lands on
//! (Bærentzen and Aanæs, 2005): exact for any closed, outward mesh,
//! concave edges included. The nearest point is the way out, so a
//! penetration deeper than half the thinnest wall pushes out the far
//! side. The vertices far from the other mesh are only bounded, through
//! its tree's box: the deepest point, which the contact-event control
//! watches, is exact.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use glam::DVec3;

use super::Candidate;

/// Triangles per leaf of the bounding-volume tree.
const LEAF: usize = 4;

/// How many meshes [`BUILT`] keeps.
const KEPT: usize = 8;

/// A triangle whose area is below this, relative to the square of the
/// mesh's size, has no normal.
const SLIVER: f64 = 1.0e-20;

/// A point within this distance of the surface, relative to the mesh's
/// size, is on it: its way out is the surface's pseudo-normal.
const ON_SURFACE: f64 = 1.0e-12;

type Key = (Vec<DVec3>, Vec<[usize; 3]>);

thread_local! {
    /// The meshes built last on this thread, most recent last.
    static BUILT: RefCell<Vec<(Key, Rc<Mesh>)>> = const { RefCell::new(Vec::new()) };
}

/// A closed, outward triangle mesh in its own frame, ready for queries.
pub(crate) struct Mesh {
    vertices: Vec<DVec3>,
    triangles: Vec<[usize; 3]>,
    /// Each triangle's outward unit normal and area.
    normals: Vec<DVec3>,
    areas: Vec<f64>,
    /// The triangles at each vertex.
    around: Vec<Vec<usize>>,
    /// Angle-weighted pseudo-normals of the vertices, and of each
    /// triangle's edges (edge `k` from corner `k` to corner `k + 1`).
    vertex_normals: Vec<DVec3>,
    edge_normals: Vec<[DVec3; 3]>,
    /// The bounding-volume tree (node 0 the root) over the triangles in
    /// `order`.
    nodes: Vec<Node>,
    order: Vec<usize>,
    /// The size scale: the bounding box's diagonal.
    size: f64,
}

/// A node of the tree: its box, and either two children or a run of
/// `order`.
struct Node {
    lo: DVec3,
    hi: DVec3,
    children: Option<(usize, usize)>,
    start: usize,
    count: usize,
}

impl Node {
    /// The squared distance from `p` to the box (0 inside).
    fn gap2(&self, p: DVec3) -> f64 {
        (p - p.clamp(self.lo, self.hi)).length_squared()
    }
}

/// Where on a triangle its nearest point to a point lies.
#[derive(Clone, Copy)]
enum Feature {
    Face,
    /// Edge `k`, from corner `k` to corner `k + 1`.
    Edge(usize),
    Vertex(usize),
}

/// The point of triangle `a b c` nearest `p`, and its feature (Ericson's
/// regions).
fn nearest_on_triangle(p: DVec3, a: DVec3, b: DVec3, c: DVec3) -> (DVec3, Feature) {
    let (ab, ac, ap) = (b - a, c - a, p - a);
    let (d1, d2) = (ab.dot(ap), ac.dot(ap));
    if d1 <= 0.0 && d2 <= 0.0 {
        return (a, Feature::Vertex(0));
    }
    let bp = p - b;
    let (d3, d4) = (ab.dot(bp), ac.dot(bp));
    if d3 >= 0.0 && d4 <= d3 {
        return (b, Feature::Vertex(1));
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return (a + ab * (d1 / (d1 - d3)), Feature::Edge(0));
    }
    let cp = p - c;
    let (d5, d6) = (ab.dot(cp), ac.dot(cp));
    if d6 >= 0.0 && d5 <= d6 {
        return (c, Feature::Vertex(2));
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return (a + ac * (d2 / (d2 - d6)), Feature::Edge(2));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return (b + (c - b) * w, Feature::Edge(1));
    }
    let denom = 1.0 / (va + vb + vc);
    (a + ab * (vb * denom) + ac * (vc * denom), Feature::Face)
}

impl Mesh {
    /// The mesh of `vertices` and `triangles`, or what is wrong with them.
    pub(crate) fn new(vertices: &[DVec3], triangles: &[[usize; 3]]) -> Result<Self, &'static str> {
        if vertices.len() < 4 || !vertices.iter().all(|v| v.is_finite()) || triangles.len() < 4 {
            return Err("a mesh needs at least four finite vertices and four triangles");
        }
        if triangles
            .iter()
            .any(|t| t.iter().any(|&i| i >= vertices.len()) || t[0] == t[1] || t[1] == t[2] || t[2] == t[0])
        {
            return Err("a mesh's triangle names a vertex it does not have, or one twice");
        }
        let (lo, hi) = vertices
            .iter()
            .fold((vertices[0], vertices[0]), |(lo, hi), v| (lo.min(*v), hi.max(*v)));
        let size = (hi - lo).length();
        // Closed and consistently turned: each edge once each way.
        let mut directed: HashMap<(usize, usize), usize> = HashMap::with_capacity(3 * triangles.len());
        for (t, &[a, b, c]) in triangles.iter().enumerate() {
            for e in [(a, b), (b, c), (c, a)] {
                if directed.insert(e, t).is_some() {
                    return Err(CLOSED);
                }
            }
        }
        if directed.keys().any(|&(a, b)| !directed.contains_key(&(b, a))) {
            return Err(CLOSED);
        }
        let mut normals = Vec::with_capacity(triangles.len());
        let mut areas = Vec::with_capacity(triangles.len());
        let mut volume = 0.0;
        for &[a, b, c] in triangles {
            let (a, b, c) = (vertices[a], vertices[b], vertices[c]);
            let cross = (b - a).cross(c - a);
            let twice = cross.length();
            if twice <= SLIVER * size * size {
                return Err("a mesh's triangle has no area");
            }
            normals.push(cross / twice);
            areas.push(0.5 * twice);
            volume += a.dot(b.cross(c)) / 6.0;
        }
        if volume <= 0.0 {
            return Err("a mesh's triangles face inward: list each one's corners anticlockwise seen from outside");
        }
        let mut around = vec![Vec::new(); vertices.len()];
        let mut vertex_normals = vec![DVec3::ZERO; vertices.len()];
        for (t, tri) in triangles.iter().enumerate() {
            for k in 0..3 {
                let (v, next, prev) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
                around[v].push(t);
                let angle = (vertices[next] - vertices[v]).angle_between(vertices[prev] - vertices[v]);
                vertex_normals[v] += angle * normals[t];
            }
        }
        let edge_normals = triangles
            .iter()
            .enumerate()
            .map(|(t, tri)| {
                std::array::from_fn(|k| {
                    let other = directed[&(tri[(k + 1) % 3], tri[k])];
                    normals[t] + normals[other]
                })
            })
            .collect();
        let mut mesh = Self {
            vertices: vertices.to_vec(),
            triangles: triangles.to_vec(),
            normals,
            areas,
            around,
            vertex_normals,
            edge_normals,
            nodes: Vec::new(),
            order: (0..triangles.len()).collect(),
            size,
        };
        mesh.build_tree();
        Ok(mesh)
    }

    /// The mesh of `vertices` and `triangles` built once for a run of
    /// force evaluations, as [`crate::cam::Outline::shared`].
    pub(crate) fn shared(vertices: &[DVec3], triangles: &[[usize; 3]]) -> Result<Rc<Self>, &'static str> {
        if let Some(mesh) = BUILT.with_borrow(|built| {
            built
                .iter()
                .find(|((v, t), _)| v.as_slice() == vertices && t.as_slice() == triangles)
                .map(|(_, m)| m.clone())
        }) {
            return Ok(mesh);
        }
        let mesh = Rc::new(Self::new(vertices, triangles)?);
        BUILT.with_borrow_mut(|built| {
            if built.len() == KEPT {
                built.remove(0);
            }
            built.push(((vertices.to_vec(), triangles.to_vec()), mesh.clone()));
        });
        Ok(mesh)
    }

    /// Build the tree: split at the median of the triangles' centres along
    /// their spread's longest axis, down to [`LEAF`] triangles.
    fn build_tree(&mut self) {
        let corners = |t: usize| self.triangles[t].map(|i| self.vertices[i]);
        let centres: Vec<DVec3> = (0..self.triangles.len())
            .map(|t| corners(t).iter().fold(DVec3::ZERO, |s, v| s + *v) / 3.0)
            .collect();
        let bounds: Vec<(DVec3, DVec3)> = (0..self.triangles.len())
            .map(|t| {
                let [a, b, c] = corners(t);
                (a.min(b).min(c), a.max(b).max(c))
            })
            .collect();
        let mut nodes = Vec::new();
        let mut order = std::mem::take(&mut self.order);
        split(&mut nodes, &mut order, 0, &centres, &bounds);
        self.nodes = nodes;
        self.order = order;

        fn split(
            nodes: &mut Vec<Node>,
            items: &mut [usize],
            start: usize,
            centres: &[DVec3],
            bounds: &[(DVec3, DVec3)],
        ) -> usize {
            let (lo, hi) = items.iter().fold((DVec3::INFINITY, DVec3::NEG_INFINITY), |(lo, hi), &t| {
                (lo.min(bounds[t].0), hi.max(bounds[t].1))
            });
            let index = nodes.len();
            nodes.push(Node {
                lo,
                hi,
                children: None,
                start,
                count: items.len(),
            });
            let (clo, chi) = items.iter().fold((DVec3::INFINITY, DVec3::NEG_INFINITY), |(lo, hi), &t| {
                (lo.min(centres[t]), hi.max(centres[t]))
            });
            let spread = chi - clo;
            if items.len() <= LEAF || spread.max_element() <= 0.0 {
                return index;
            }
            let axis = if spread.x >= spread.y && spread.x >= spread.z {
                0
            } else if spread.y >= spread.z {
                1
            } else {
                2
            };
            let middle = items.len() / 2;
            items.select_nth_unstable_by(middle, |a, b| centres[*a][axis].total_cmp(&centres[*b][axis]));
            let (left, right) = items.split_at_mut(middle);
            let l = split(nodes, left, start, centres, bounds);
            let r = split(nodes, right, start + middle, centres, bounds);
            nodes[index].children = Some((l, r));
            index
        }
    }

    /// The surface point nearest `p`: its squared distance, the point, its
    /// triangle and its feature there.
    fn nearest(&self, p: DVec3) -> (f64, DVec3, usize, Feature) {
        let mut best = (f64::INFINITY, p, 0, Feature::Face);
        let mut stack = vec![0];
        while let Some(n) = stack.pop() {
            let node = &self.nodes[n];
            if node.gap2(p) >= best.0 {
                continue;
            }
            match node.children {
                Some((l, r)) => {
                    // The nearer child is searched first.
                    let (near, far) = if self.nodes[l].gap2(p) <= self.nodes[r].gap2(p) { (l, r) } else { (r, l) };
                    stack.push(far);
                    stack.push(near);
                }
                None => {
                    for &t in &self.order[node.start..node.start + node.count] {
                        let [a, b, c] = self.triangles[t].map(|i| self.vertices[i]);
                        let (q, feature) = nearest_on_triangle(p, a, b, c);
                        let d2 = (p - q).length_squared();
                        if d2 < best.0 {
                            best = (d2, q, t, feature);
                        }
                    }
                }
            }
        }
        best
    }

    /// The signed distance from `p` to the surface (negative inside), and
    /// the unit direction from the nearest surface point that leads out:
    /// toward `p` outside, away from it inside; on the surface, its
    /// pseudo-normal.
    fn signed(&self, p: DVec3) -> (f64, DVec3) {
        let (d2, q, t, feature) = self.nearest(p);
        let pseudo = match feature {
            Feature::Face => self.normals[t],
            Feature::Edge(k) => self.edge_normals[t][k],
            Feature::Vertex(k) => self.vertex_normals[self.triangles[t][k]],
        };
        let distance = d2.sqrt();
        let sign = if (p - q).dot(pseudo) < 0.0 { -1.0 } else { 1.0 };
        let out = if distance > ON_SURFACE * self.size {
            sign * (p - q) / distance
        } else {
            pseudo.normalize()
        };
        (sign * distance, out)
    }

    /// The area vertex `v` carries pushed along `push` (in the mesh's
    /// frame): a third of each triangle at it, projected onto the push
    /// where the triangle faces against it.
    fn share(&self, v: usize, push: DVec3) -> f64 {
        self.around[v]
            .iter()
            .map(|&t| self.areas[t] / 3.0 * (-self.normals[t].dot(push)).max(0.0))
            .sum()
    }
}

const CLOSED: &str =
    "a mesh's triangles must close it: each edge shared by two triangles, running opposite ways (each anticlockwise seen from outside)";

/// A mesh placed in the world.
pub(crate) struct PosedMesh {
    mesh: Rc<Mesh>,
    origin: DVec3,
    axes: [DVec3; 3],
    vertices: Vec<DVec3>,
}

impl PosedMesh {
    /// `mesh` with its frame at `origin`, along `axes`.
    pub(crate) fn new(mesh: Rc<Mesh>, origin: DVec3, axes: [DVec3; 3]) -> Self {
        let vertices = mesh.vertices.iter().map(|v| origin + world(&axes, *v)).collect();
        Self {
            mesh,
            origin,
            axes,
            vertices,
        }
    }

    fn local(&self, x: DVec3) -> DVec3 {
        let d = x - self.origin;
        DVec3::new(d.dot(self.axes[0]), d.dot(self.axes[1]), d.dot(self.axes[2]))
    }

    fn local_direction(&self, v: DVec3) -> DVec3 {
        DVec3::new(v.dot(self.axes[0]), v.dot(self.axes[1]), v.dot(self.axes[2]))
    }

    /// Each vertex against another geometry, which gives its penetration
    /// and the unit normal pushing it out (`touch`, from the vertex's
    /// index and world position); `weight`, the part of its area it
    /// carries.
    pub(super) fn vertices_against(&self, weight: f64, touch: impl Fn(usize, DVec3) -> (f64, DVec3)) -> Vec<Candidate> {
        self.vertices
            .iter()
            .enumerate()
            .map(|(i, &v)| {
                let (depth, normal) = touch(i, v);
                // A vertex apart carries nothing; most of a large mesh is.
                let share = if depth > 0.0 {
                    weight * self.mesh.share(i, self.local_direction(normal))
                } else {
                    0.0
                };
                Candidate {
                    point: v + 0.5 * depth.max(0.0) * normal,
                    normal,
                    depth,
                    share,
                    beyond: 0.0,
                }
            })
            .collect()
    }

    /// The unit normal out of the mesh at vertex `i`, in the world: the
    /// way a point there leaves it.
    pub(super) fn vertex_normal(&self, i: usize) -> DVec3 {
        world(&self.axes, self.mesh.vertex_normals[i]).normalize_or(DVec3::Z)
    }

    /// Each of this mesh's vertices against `other`'s surface: its
    /// penetration and the normal pushing it out of `other`. A vertex
    /// outside `other`'s tree's box is only bounded by the box, unless it
    /// might be the nearest of all (the module notes).
    fn pressed_into(&self, other: &PosedMesh) -> Vec<(f64, DVec3)> {
        let tree = &other.mesh.nodes[0];
        let exact = |p: DVec3| {
            let (signed, out) = other.mesh.signed(p);
            (-signed, world(&other.axes, out))
        };
        let mut out = vec![(0.0, DVec3::ZERO); self.vertices.len()];
        // The least gap found exactly (0 once anything touches).
        let mut least = f64::INFINITY;
        let mut beyond = Vec::new();
        for (i, v) in self.vertices.iter().enumerate() {
            let p = other.local(*v);
            let gap = tree.gap2(p).sqrt();
            if gap > 0.0 {
                beyond.push((gap, i, p));
            } else {
                out[i] = exact(p);
                least = least.min((-out[i].0).max(0.0));
            }
        }
        beyond.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (gap, i, p) in beyond {
            if gap < least {
                out[i] = exact(p);
                least = least.min((-out[i].0).max(0.0));
            } else {
                let away = (p - p.clamp(tree.lo, tree.hi)) / gap;
                out[i] = (-gap, world(&other.axes, away));
            }
        }
        out
    }
}

fn world(axes: &[DVec3; 3], v: DVec3) -> DVec3 {
    v.x * axes[0] + v.y * axes[1] + v.z * axes[2]
}

/// Two meshes (`a` the first geometry): each one's vertices pressed out
/// of the other, each carrying half its area; the normals push `a`.
pub(super) fn meshes(a: &PosedMesh, b: &PosedMesh) -> Vec<Candidate> {
    let into_b = a.pressed_into(b);
    let into_a = b.pressed_into(a);
    let mut out = a.vertices_against(0.5, |i, _| into_b[i]);
    out.extend(b.vertices_against(0.5, |i, _| into_a[i]).into_iter().map(|mut c| {
        c.normal = -c.normal;
        c
    }));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The surface of the filled cells of a `dims` lattice of `cell`-sized
    /// boxes from the origin: a closed, outward mesh (no two filled cells
    /// may share only an edge).
    fn voxels(dims: [usize; 3], cell: DVec3, filled: impl Fn(usize, usize, usize) -> bool) -> (Vec<DVec3>, Vec<[usize; 3]>) {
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
                vertices.push(DVec3::new(p[0] as f64, p[1] as f64, p[2] as f64) * cell);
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

    /// An L: a 4×4×1 slab with a 1×4×3 wall on one side.
    fn l_shape() -> (Vec<DVec3>, Vec<[usize; 3]>, impl Fn(DVec3) -> bool) {
        let filled = |i: usize, _j: usize, k: usize| k == 0 || i == 0;
        let (v, t) = voxels([4, 4, 4], DVec3::splat(0.25), filled);
        let inside = move |p: DVec3| {
            let c = p / 0.25;
            (0.0..4.0).contains(&c.x)
                && (0.0..4.0).contains(&c.y)
                && (0.0..4.0).contains(&c.z)
                && filled(c.x as usize, c.y as usize, c.z as usize)
        };
        (v, t, inside)
    }

    #[test]
    fn bad_meshes_are_refused() {
        let (v, t) = voxels([1, 1, 1], DVec3::ONE, |_, _, _| true);
        assert!(Mesh::new(&v, &t).is_ok());
        let open = &t[1..];
        assert_eq!(Mesh::new(&v, open).err(), Some(CLOSED));
        let flipped: Vec<[usize; 3]> = t.iter().map(|&[a, b, c]| [a, c, b]).collect();
        assert!(Mesh::new(&v, &flipped).err().unwrap().contains("inward"));
        let mut one_turned = t.clone();
        one_turned[3] = [t[3][0], t[3][2], t[3][1]];
        assert_eq!(Mesh::new(&v, &one_turned).err(), Some(CLOSED));
        let mut wrong = t.clone();
        wrong[0][1] = 99;
        assert!(Mesh::new(&v, &wrong).err().unwrap().contains("does not have"));
        let mut nan = v.clone();
        nan[0].x = f64::NAN;
        assert!(Mesh::new(&nan, &t).is_err());
    }

    /// The signed distance of a non-convex mesh, against brute force over
    /// every triangle and the lattice's own inside test, at points all
    /// around it — concave edges and corners included.
    #[test]
    fn the_signed_distance_of_an_l() {
        let (v, t, inside) = l_shape();
        let mesh = Mesh::new(&v, &t).unwrap();
        let mut seed = 99_u64;
        let mut rand = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..3000 {
            let p = DVec3::new(rand(), rand(), rand()) * 1.4 - DVec3::splat(0.2);
            let brute = t
                .iter()
                .map(|tri| {
                    let (q, _) = nearest_on_triangle(p, v[tri[0]], v[tri[1]], v[tri[2]]);
                    (p - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            let (signed, out) = mesh.signed(p);
            assert!((signed.abs() - brute).abs() < 1e-14, "{p}: {signed} vs {brute}");
            assert_eq!(signed < 0.0, inside(p), "{p}: side");
            // Stepping out along `out` by the depth lands on the surface.
            let surface = p + out * (-signed);
            assert!(mesh.nearest(surface).0.sqrt() < 1e-12, "{p}");
        }
    }

    /// A flat lattice's inner vertex carries a cell's area pressed square,
    /// its cosine pressed aslant, and nothing from behind.
    #[test]
    fn a_vertex_carries_its_area_facing_the_push() {
        let h = 0.1;
        let (v, t) = voxels([4, 4, 1], DVec3::splat(h), |_, _, _| true);
        let mesh = Mesh::new(&v, &t).unwrap();
        let inner = v.iter().position(|p| *p == DVec3::new(2.0 * h, 2.0 * h, h)).unwrap();
        assert!((mesh.share(inner, -DVec3::Z) - h * h).abs() < 1e-15);
        let slant = DVec3::new(0.0, 0.6, -0.8);
        assert!((mesh.share(inner, slant) - 0.8 * h * h).abs() < 1e-15);
        assert_eq!(mesh.share(inner, DVec3::Z), 0.0);
        // A top edge's vertex: the wall's triangles carry nothing.
        let edge = v.iter().position(|p| *p == DVec3::new(0.0, 2.0 * h, h)).unwrap();
        assert!((mesh.share(edge, -DVec3::Z) - 0.5 * h * h).abs() < 1e-15);
    }
}
