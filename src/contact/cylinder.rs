//! Cylinders ([`super::ContactGeometry::Cylinder`]): a disc of `radius`
//! swept along the marker's Z from `−half` to `+half`, flat at its ends.
//!
//! **Exact** against a plane, a point, a sphere, a capsule and a mesh:
//! - on a plane, each end's rim offers three points, the deepest and two a
//!   third of a turn either side of it. A cylinder standing on an end rests
//!   on that end's three; one lying on its side rests on the deepest point
//!   of each rim, a line contact through its two ends (as a capsule rests on
//!   its end spheres), and rolls on them exactly. Upright, the deepest
//!   direction is undefined and the marker's X stands for it: three points
//!   a third of a turn apart give the same force and the same restoring
//!   couple whichever way they face, for a linear law exactly;
//! - a point or a sphere meets its nearest point (from inside, out through
//!   the nearest face); a capsule its two ends and its axis's deepest point,
//!   as against a box; a mesh's vertices are pressed out of it.
//!
//! **Faceted** against a box, a convex polyhedron or another cylinder: a
//! prism of [`FACETS`] sides, its corners on the circle, met by the
//! separating-axis test of convex polyhedra. Lying on a face, it rests on
//! the four corners of one side; rolling over a face, it rides over the
//! prism's edges by up to `r·(1 − cos(π/FACETS))`, 0.12 % of the radius.

use std::f64::consts::TAU;
use std::rc::Rc;

use glam::DVec3;

use super::convex::{Hull, Posed};
use super::{sphere_plane, Candidate};

/// Sides of the prism a cylinder is taken as against a box, a convex
/// polyhedron or another cylinder.
pub(super) const FACETS: usize = 64;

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

    /// Against a plane through `p` with outward normal `n`: three points on
    /// each end's rim (the module notes), the lower end's first.
    pub(super) fn against_plane(&self, p: DVec3, n: DVec3) -> Vec<Candidate> {
        let [ex, _, ez] = self.axes;
        // The direction across the ends that goes deepest.
        let down = -(n - n.dot(ez) * ez);
        let first = if down.length() > UPRIGHT { down.normalize() } else { ex };
        let second = ez.cross(first);
        let mut out = Vec::with_capacity(6);
        for side in [-1.0, 1.0] {
            let end = self.center + side * self.half * ez;
            for k in 0..3 {
                let (s, c) = (TAU * k as f64 / 3.0).sin_cos();
                let rim = end + self.radius * (c * first + s * second);
                out.push(sphere_plane(rim, 0.0, p, n));
            }
        }
        out
    }

    /// The prism of [`FACETS`] sides it is taken as against a box, a convex
    /// polyhedron or another cylinder.
    pub(super) fn prism(&self) -> Posed {
        Posed::new(prism_hull(self.radius, self.half), self.center, &self.axes)
    }
}

/// The hull of a prism of [`FACETS`] sides, its corners on the circle of
/// `radius`, from `−half` to `+half` along Z.
fn prism_hull(radius: f64, half: f64) -> Rc<Hull> {
    let mut points = Vec::with_capacity(2 * FACETS);
    for z in [-half, half] {
        for k in 0..FACETS {
            let (s, c) = (TAU * k as f64 / FACETS as f64).sin_cos();
            points.push(DVec3::new(radius * c, radius * s, z));
        }
    }
    Hull::shared(&points).expect("a valid prism")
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
    /// depth; standing: the lower end's three, a third of a turn apart.
    #[test]
    fn a_plane_meets_the_rims() {
        let lying = Cylinder {
            center: DVec3::new(0.0, 0.0, 0.499),
            axes: [DVec3::X, DVec3::Z, -DVec3::Y],
            radius: 0.5,
            half: 1.0,
        };
        let points = lying.against_plane(DVec3::ZERO, DVec3::Z);
        assert_eq!(points.len(), 6);
        for c in [&points[0], &points[3]] {
            assert!((c.depth - 1e-3).abs() < 1e-15 && (c.point.z + 5e-4).abs() < 1e-12, "{:?}", c.point);
        }
        assert!(points.iter().filter(|c| c.depth > 0.0).count() == 2);
        let standing = Cylinder {
            center: DVec3::new(0.0, 0.0, 0.999),
            ..upright()
        };
        let points = standing.against_plane(DVec3::ZERO, DVec3::Z);
        let touching: Vec<&Candidate> = points.iter().filter(|c| c.depth > 0.0).collect();
        assert_eq!(touching.len(), 3);
        let centroid = touching.iter().fold(DVec3::ZERO, |s, c| s + c.point) / 3.0;
        assert!(centroid.truncate().length() < 1e-15, "{centroid}");
    }
}
