//! Cam profiles, the outline of [`crate::ContactGeometry::Profile`]: a
//! closed curve in a marker's XY plane, drawn with the sketch curves of
//! gcs (<https://github.com/cad-rs/gcs>): lines and arcs, or one circle.
//! The outline is extruded along the marker's Z without end, as the
//! planar cam of a planar mechanism.
//!
//! A profile is a list of [`ProfileSegment`]s, gcs's entity kind with its
//! parameters. [`ProfileSegment::from_sketch`] takes them straight from a
//! gcs sketch, so a cam drawn and solved there is the cam that touches here.
//! The segments go round the outline in order, each meeting the next end
//! to end, either way round. The material is the region they enclose.
//!
//! This module is the profile's plane geometry: the outline oriented
//! counter-clockwise, whether a point is inside it, and the contact
//! candidates against a disc (a knife edge or a roller) and against a
//! line (a flat face). Each candidate belongs to one feature of the
//! outline: a segment's interior or a corner between two segments.
//! - **Against a disc**, a feature carries force only where the disc's
//!   centre lies in its own region: a segment where its nearest point is
//!   inside the segment, a corner where it is the nearest point of both
//!   segments meeting there. A smooth join therefore hands the contact on
//!   without counting it twice. A roller in a concave notch presses on both
//!   flanks. A centre that has passed inside the material is pushed out
//!   through the nearest point of the outline.
//! - **Against a flat face**, the candidates are the corners and the
//!   lowest points of the convex arcs, and each carries force where it is
//!   a lowest point of the outline along the face's normal.
//!
//! A candidate outside its region reports its geometric overlap without
//! force (share 0), so every candidate's overlap stays continuous for the
//! integrator's contact-event control.

use std::f64::consts::TAU;

use glam::DVec2;
use rcad_gcs::{EntityId, EntityKind, Sketch};
use serde::{Deserialize, Serialize};

/// The endpoints of consecutive segments must meet to this fraction of the
/// outline's size.
const JOIN_TOL: f64 = 1.0e-9;

/// One curve of a cam profile: gcs's entity kind and its parameters, in the
/// profile marker's XY plane (m, rad):
/// - a line: `[x1, y1, x2, y2]`;
/// - an arc: `[cx, cy, r, start_angle, end_angle]`, counter-clockwise from
///   start to end;
/// - a circle: `[cx, cy, r]`, alone as the whole profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProfileSegment {
    pub kind: EntityKind,
    pub params: Vec<f64>,
}

impl ProfileSegment {
    /// Sketch entity `id` as a profile segment: its kind and its current
    /// parameters, solved or not.
    pub fn from_sketch(sketch: &Sketch, id: EntityId) -> Self {
        Self {
            kind: sketch.entities[id].kind,
            params: sketch.entity_params(id).to_vec(),
        }
    }

    pub fn line(from: DVec2, to: DVec2) -> Self {
        Self {
            kind: EntityKind::Line,
            params: vec![from.x, from.y, to.x, to.y],
        }
    }

    /// The arc of radius `r` about `center` from `start` to `end`
    /// (radians), counter-clockwise.
    pub fn arc(center: DVec2, r: f64, start: f64, end: f64) -> Self {
        Self {
            kind: EntityKind::Arc,
            params: vec![center.x, center.y, r, start, end],
        }
    }

    pub fn circle(center: DVec2, r: f64) -> Self {
        Self {
            kind: EntityKind::Circle,
            params: vec![center.x, center.y, r],
        }
    }
}

/// A piece of the oriented outline.
#[derive(Debug, Clone, Copy)]
enum Piece {
    Line { a: DVec2, b: DVec2 },
    /// Centre, radius, the angle travel starts at and the signed angle
    /// travelled (counter-clockwise positive).
    Arc { c: DVec2, r: f64, start: f64, sweep: f64 },
    Circle { c: DVec2, r: f64 },
}

/// Where a piece's nearest point to a point lies.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Nearest {
    Inside(DVec2),
    Start,
    End,
}

fn unit(angle: f64) -> DVec2 {
    DVec2::new(angle.cos(), angle.sin())
}

/// `x` wrapped into `[0, 2π)`.
fn wrap(x: f64) -> f64 {
    let w = x.rem_euclid(TAU);
    if w >= TAU {
        0.0
    } else {
        w
    }
}

impl Piece {
    fn start(&self) -> DVec2 {
        match *self {
            Piece::Line { a, .. } => a,
            Piece::Arc { c, r, start, .. } => c + r * unit(start),
            Piece::Circle { c, r } => c + r * DVec2::X,
        }
    }

    fn end(&self) -> DVec2 {
        match *self {
            Piece::Line { b, .. } => b,
            Piece::Arc { c, r, start, sweep } => c + r * unit(start + sweep),
            Piece::Circle { c, r } => c + r * DVec2::X,
        }
    }

    fn reversed(self) -> Piece {
        match self {
            Piece::Line { a, b } => Piece::Line { a: b, b: a },
            Piece::Arc { c, r, start, sweep } => Piece::Arc {
                c,
                r,
                start: start + sweep,
                sweep: -sweep,
            },
            circle => circle,
        }
    }

    /// The direction of travel at an angle on an arc.
    fn arc_tangent(angle: f64, sweep: f64) -> DVec2 {
        sweep.signum() * DVec2::new(-angle.sin(), angle.cos())
    }

    /// The direction of travel where the piece starts and where it ends.
    fn tangents(&self) -> (DVec2, DVec2) {
        match *self {
            Piece::Line { a, b } => {
                let t = (b - a).normalize();
                (t, t)
            }
            Piece::Arc { start, sweep, .. } => (
                Self::arc_tangent(start, sweep),
                Self::arc_tangent(start + sweep, sweep),
            ),
            Piece::Circle { .. } => (DVec2::Y, DVec2::Y),
        }
    }

    /// `½∮(x dy − y dx)` along the piece: summed round the outline, its
    /// signed area.
    fn area(&self) -> f64 {
        match *self {
            Piece::Line { a, b } => 0.5 * a.perp_dot(b),
            Piece::Arc { c, r, start, sweep } => {
                let end = start + sweep;
                0.5 * (r * (c.x * (end.sin() - start.sin()) - c.y * (end.cos() - start.cos())) + r * r * sweep)
            }
            Piece::Circle { r, .. } => 0.5 * TAU * r * r,
        }
    }

    /// Whether the direction `angle` from an arc's centre falls strictly
    /// inside the arc (always on a circle).
    fn spans(&self, angle: f64) -> bool {
        match *self {
            Piece::Arc { start, sweep, .. } => {
                let along = wrap((angle - start) * sweep.signum());
                along > 0.0 && along < sweep.abs()
            }
            Piece::Circle { .. } => true,
            Piece::Line { .. } => false,
        }
    }

    /// The piece's nearest point to `p`.
    fn nearest(&self, p: DVec2) -> Nearest {
        match *self {
            Piece::Line { a, b } => {
                let d = b - a;
                let t = (p - a).dot(d) / d.length_squared();
                if t <= 0.0 {
                    Nearest::Start
                } else if t >= 1.0 {
                    Nearest::End
                } else {
                    Nearest::Inside(a + t * d)
                }
            }
            Piece::Arc { c, r, .. } | Piece::Circle { c, r } => {
                let rel = p - c;
                if rel.length_squared() > 0.0 && self.spans(rel.y.atan2(rel.x)) {
                    return Nearest::Inside(c + r * rel.normalize());
                }
                if matches!(self, Piece::Circle { .. }) {
                    return Nearest::Inside(c + r * DVec2::X);
                }
                if p.distance_squared(self.start()) <= p.distance_squared(self.end()) {
                    Nearest::Start
                } else {
                    Nearest::End
                }
            }
        }
    }

    /// The outward normal at a point `q` of the piece (the outline runs
    /// counter-clockwise, material on its left).
    fn outward(&self, q: DVec2) -> DVec2 {
        match *self {
            Piece::Line { a, b } => {
                let t = (b - a).normalize();
                DVec2::new(t.y, -t.x)
            }
            Piece::Arc { c, sweep, .. } => sweep.signum() * (q - c).normalize(),
            Piece::Circle { c, .. } => (q - c).normalize(),
        }
    }

    /// How many times the ray from `p` along `+X` crosses the piece.
    fn crossings(&self, p: DVec2) -> usize {
        match *self {
            Piece::Line { a, b } => {
                if (a.y > p.y) != (b.y > p.y) {
                    let x = a.x + (p.y - a.y) * (b.x - a.x) / (b.y - a.y);
                    usize::from(x > p.x)
                } else {
                    0
                }
            }
            Piece::Arc { c, r, .. } | Piece::Circle { c, r } => {
                let dy = p.y - c.y;
                if dy.abs() >= r {
                    return 0;
                }
                let dx = (r * r - dy * dy).sqrt();
                [dx, -dx]
                    .into_iter()
                    .filter(|x| c.x + x > p.x && self.spans(dy.atan2(*x)))
                    .count()
            }
        }
    }
}

/// A profile's outline: its pieces end to end, counter-clockwise.
#[derive(Debug, Clone)]
pub(crate) struct Outline {
    pieces: Vec<Piece>,
}

/// One contact candidate in the profile's plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Touch {
    /// The outline's point.
    pub point: DVec2,
    /// Unit normal, pointing the way the contact pushes the other shape.
    pub normal: DVec2,
    /// Overlap (positive when overlapping).
    pub depth: f64,
    /// 1 where the feature carries the contact, 0 where it only reports
    /// its overlap.
    pub share: f64,
}

impl Outline {
    /// The outline of `segments`, or what is wrong with them.
    pub(crate) fn new(segments: &[ProfileSegment]) -> Result<Self, &'static str> {
        let mut pieces = Vec::with_capacity(segments.len());
        for s in segments {
            let p = &s.params;
            let finite = p.iter().all(|v| v.is_finite());
            let piece = match (s.kind, p.len()) {
                (EntityKind::Line, 4) => Piece::Line {
                    a: DVec2::new(p[0], p[1]),
                    b: DVec2::new(p[2], p[3]),
                },
                (EntityKind::Arc, 5) => {
                    let sweep = wrap(p[4] - p[3]);
                    Piece::Arc {
                        c: DVec2::new(p[0], p[1]),
                        r: p[2],
                        start: p[3],
                        sweep: if sweep == 0.0 { TAU } else { sweep },
                    }
                }
                (EntityKind::Circle, 3) => Piece::Circle {
                    c: DVec2::new(p[0], p[1]),
                    r: p[2],
                },
                _ => return Err("a cam profile is made of lines, arcs or one circle, with gcs's parameters"),
            };
            let degenerate = match piece {
                Piece::Line { a, b } => a == b,
                Piece::Arc { r, .. } | Piece::Circle { r, .. } => r <= 0.0,
            };
            if !finite || degenerate {
                return Err("a cam profile segment has non-finite numbers, no length or no radius");
            }
            pieces.push(piece);
        }
        match pieces.as_slice() {
            [] => return Err("a cam profile needs at least one segment"),
            [Piece::Circle { .. }] => return Ok(Self { pieces }),
            many if many.iter().any(|p| matches!(p, Piece::Circle { .. })) => {
                return Err("a circle is a cam profile on its own, not a segment of one");
            }
            _ => {}
        }
        let size = pieces
            .iter()
            .flat_map(|p| [p.start(), p.end()])
            .fold(0.0_f64, |m, v| m.max(v.abs().max_element()));
        let tol = JOIN_TOL * size.max(1.0);
        let meets = |a: DVec2, b: DVec2| a.distance(b) <= tol;
        // Turn each piece so that it starts where the last one ended.
        let n = pieces.len();
        if n > 1 && !(meets(pieces[0].end(), pieces[1].start()) || meets(pieces[0].end(), pieces[1].end())) {
            pieces[0] = pieces[0].reversed();
        }
        for k in 1..n {
            let end = pieces[k - 1].end();
            if meets(pieces[k].end(), end) && !meets(pieces[k].start(), end) {
                pieces[k] = pieces[k].reversed();
            }
            if !meets(pieces[k].start(), end) {
                return Err("a cam profile's segments must meet end to end, in order");
            }
        }
        if !meets(pieces[n - 1].end(), pieces[0].start()) {
            return Err("a cam profile must close: its last segment ends where the first begins");
        }
        let area: f64 = pieces.iter().map(Piece::area).sum();
        if area.abs() <= tol * tol {
            return Err("a cam profile must enclose an area");
        }
        if area < 0.0 {
            pieces = pieces.into_iter().rev().map(Piece::reversed).collect();
        }
        Ok(Self { pieces })
    }

    /// Candidates per outline: one per piece, then one per corner (none on
    /// a circle).
    pub(crate) fn candidates(&self) -> usize {
        if self.is_circle() {
            1
        } else {
            2 * self.pieces.len()
        }
    }

    fn is_circle(&self) -> bool {
        matches!(self.pieces.as_slice(), [Piece::Circle { .. }])
    }

    /// Whether `p` is inside the material (even-odd crossings of a ray).
    pub(crate) fn contains(&self, p: DVec2) -> bool {
        self.pieces.iter().map(|piece| piece.crossings(p)).sum::<usize>() % 2 == 1
    }

    /// The corner where piece `k` starts: its point and the directions
    /// leaving it along the piece before and the piece after.
    fn corner(&self, k: usize) -> (DVec2, DVec2, DVec2) {
        let before = &self.pieces[(k + self.pieces.len() - 1) % self.pieces.len()];
        let after = &self.pieces[k];
        (after.start(), -before.tangents().1, after.tangents().0)
    }

    /// The candidates against a disc of `radius` centred at `p` (a knife
    /// edge at radius 0, a roller): pieces, then corners (see the module
    /// notes). The normal pushes the disc.
    pub(crate) fn against_disc(&self, p: DVec2, radius: f64) -> Vec<Touch> {
        let n = self.pieces.len();
        let nearest: Vec<Nearest> = self.pieces.iter().map(|piece| piece.nearest(p)).collect();
        let mut out = Vec::with_capacity(self.candidates());
        // (point, own region, outward normal there)
        let mut features: Vec<(DVec2, bool, DVec2)> = Vec::with_capacity(self.candidates());
        for (piece, near) in self.pieces.iter().zip(&nearest) {
            let (q, own) = match *near {
                Nearest::Inside(q) => (q, true),
                Nearest::Start => (piece.start(), false),
                Nearest::End => (piece.end(), false),
            };
            features.push((q, own, piece.outward(q)));
        }
        if !self.is_circle() {
            for k in 0..n {
                let own = nearest[k] == Nearest::Start && nearest[(k + n - 1) % n] == Nearest::End;
                let (v, _, _) = self.corner(k);
                let before = &self.pieces[(k + n - 1) % n];
                let outward = (before.outward(v) + self.pieces[k].outward(v)).normalize_or_zero();
                features.push((v, own, outward));
            }
        }
        let inside = self.contains(p);
        // From inside, only the outline's nearest point pushes out.
        let deepest = inside
            .then(|| {
                features
                    .iter()
                    .enumerate()
                    .filter(|(_, f)| f.1)
                    .min_by(|a, b| p.distance(a.1 .0).total_cmp(&p.distance(b.1 .0)))
                    .map(|(i, _)| i)
            })
            .flatten();
        for (i, (q, own, outward)) in features.into_iter().enumerate() {
            let d = p.distance(q);
            let away = if d > 0.0 { (p - q) / d } else { outward };
            let (normal, depth, share) = if inside {
                let carries = deepest == Some(i);
                (-away, radius + d, if carries { 1.0 } else { 0.0 })
            } else {
                (away, radius - d, if own { 1.0 } else { 0.0 })
            };
            out.push(Touch {
                point: q,
                normal,
                depth,
                share,
            });
        }
        out
    }

    /// The candidates against a flat face through `o` whose material lies
    /// on the `−n` side (`n` a unit normal in the profile's plane): pieces
    /// (a convex arc's lowest point), then corners. The normal pushes the
    /// profile.
    pub(crate) fn against_face(&self, o: DVec2, n: DVec2) -> Vec<Touch> {
        let height = |q: DVec2| (q - o).dot(n);
        let mut out = Vec::with_capacity(self.candidates());
        let lowest_dir = (-n).y.atan2((-n).x);
        for piece in &self.pieces {
            let convex = match *piece {
                Piece::Arc { sweep, .. } => sweep > 0.0,
                Piece::Circle { .. } => true,
                Piece::Line { .. } => false,
            };
            let (q, own) = match *piece {
                Piece::Arc { c, r, .. } | Piece::Circle { c, r } if convex && piece.spans(lowest_dir) => {
                    (c - r * n, true)
                }
                _ => {
                    let (a, b) = (piece.start(), piece.end());
                    (if height(a) <= height(b) { a } else { b }, false)
                }
            };
            out.push(Touch {
                point: q,
                normal: n,
                depth: -height(q),
                share: if own { 1.0 } else { 0.0 },
            });
        }
        if !self.is_circle() {
            for k in 0..self.pieces.len() {
                let (v, back, ahead) = self.corner(k);
                let own = back.dot(n) >= 0.0 && ahead.dot(n) >= 0.0;
                out.push(Touch {
                    point: v,
                    normal: n,
                    depth: -height(v),
                    share: if own { 1.0 } else { 0.0 },
                });
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI};

    /// A 2 × 1 rectangle, counter-clockwise from the origin.
    fn rectangle() -> Vec<ProfileSegment> {
        let c = [
            DVec2::new(0.0, 0.0),
            DVec2::new(2.0, 0.0),
            DVec2::new(2.0, 1.0),
            DVec2::new(0.0, 1.0),
        ];
        (0..4).map(|k| ProfileSegment::line(c[k], c[(k + 1) % 4])).collect()
    }

    /// A stadium: two half circles of radius 1 about (±1, 0) joined by
    /// tangent lines; listed clockwise with some segments reversed.
    fn stadium() -> Vec<ProfileSegment> {
        vec![
            ProfileSegment::line(DVec2::new(1.0, 1.0), DVec2::new(-1.0, 1.0)),
            ProfileSegment::arc(DVec2::new(-1.0, 0.0), 1.0, FRAC_PI_2, 3.0 * FRAC_PI_2),
            ProfileSegment::line(DVec2::new(1.0, -1.0), DVec2::new(-1.0, -1.0)),
            ProfileSegment::arc(DVec2::new(1.0, 0.0), 1.0, -FRAC_PI_2, FRAC_PI_2),
        ]
    }

    #[test]
    fn outlines_orient_and_close() {
        let r = Outline::new(&rectangle()).unwrap();
        assert!(r.contains(DVec2::new(1.0, 0.5)));
        assert!(!r.contains(DVec2::new(2.5, 0.5)));
        // Clockwise input turns round, reversed segments turn round.
        let mut cw: Vec<ProfileSegment> = rectangle()
            .into_iter()
            .rev()
            .map(|s| ProfileSegment::line(DVec2::new(s.params[2], s.params[3]), DVec2::new(s.params[0], s.params[1])))
            .collect();
        cw[1] = ProfileSegment::line(DVec2::new(cw[1].params[2], cw[1].params[3]), DVec2::new(cw[1].params[0], cw[1].params[1]));
        let o = Outline::new(&cw).unwrap();
        let area: f64 = o.pieces.iter().map(Piece::area).sum();
        assert!((area - 2.0).abs() < 1e-12, "{area}");
        let s = Outline::new(&stadium()).unwrap();
        let area: f64 = s.pieces.iter().map(Piece::area).sum();
        assert!((area - (PI + 4.0)).abs() < 1e-12, "{area}");
        assert!(s.contains(DVec2::new(1.8, 0.1)) && !s.contains(DVec2::new(2.1, 0.1)));
        assert!(s.contains(DVec2::new(-1.9, -0.2)) && !s.contains(DVec2::new(0.0, 1.01)));
    }

    #[test]
    fn bad_outlines_are_refused() {
        let mut open = rectangle();
        open.pop();
        assert!(Outline::new(&open).is_err());
        let mut gap = rectangle();
        gap[2].params[0] += 1e-3;
        assert!(Outline::new(&gap).is_err());
        let point = ProfileSegment {
            kind: EntityKind::Point,
            params: vec![0.0, 0.0],
        };
        assert!(Outline::new(&[point]).is_err());
        let mut with_circle = rectangle();
        with_circle.push(ProfileSegment::circle(DVec2::ZERO, 1.0));
        assert!(Outline::new(&with_circle).is_err());
        assert!(Outline::new(&[]).is_err());
        assert!(Outline::new(&[ProfileSegment::circle(DVec2::ZERO, 0.0)]).is_err());
    }

    /// A disc touching the stadium's top line carries on that line alone;
    /// at the line's tangent join with the arc the contact hands over
    /// without being counted twice; on the arc it pushes radially.
    #[test]
    fn a_disc_hands_over_at_a_smooth_join() {
        let s = Outline::new(&stadium()).unwrap();
        let r = 0.1;
        let carried = |p: DVec2| -> Vec<(usize, f64)> {
            s.against_disc(p, r)
                .iter()
                .enumerate()
                .filter(|(_, t)| t.share > 0.0 && t.depth > 0.0)
                .map(|(i, t)| (i, t.depth))
                .collect()
        };
        let on_line = carried(DVec2::new(0.3, 1.0 + r - 0.01));
        assert_eq!(on_line.len(), 1);
        assert!((on_line[0].1 - 0.01).abs() < 1e-12);
        let at_join = carried(DVec2::new(1.0, 1.0 + r - 0.01));
        assert!(at_join.len() <= 1, "{at_join:?}");
        let p = DVec2::new(1.0, 0.0) + (1.0 + r - 0.01) * unit(0.7);
        let on_arc = carried(p);
        assert_eq!(on_arc.len(), 1);
        assert!((on_arc[0].1 - 0.01).abs() < 1e-12);
    }

    /// A roller in a concave notch presses on both flanks; a knife edge
    /// inside the material is pushed out through the nearest side.
    #[test]
    fn a_notch_and_a_buried_point() {
        // A square with a V notch cut into its top: (0,0) (2,0) (2,2) (1,1) (0,2).
        let v = [
            DVec2::new(0.0, 0.0),
            DVec2::new(2.0, 0.0),
            DVec2::new(2.0, 2.0),
            DVec2::new(1.0, 1.0),
            DVec2::new(0.0, 2.0),
        ];
        let segs: Vec<ProfileSegment> = (0..5).map(|k| ProfileSegment::line(v[k], v[(k + 1) % 5])).collect();
        let o = Outline::new(&segs).unwrap();
        let r = 0.2;
        // Centre on the notch's axis, a little low.
        let p = DVec2::new(1.0, 1.0 + r * 2.0_f64.sqrt() - 0.01);
        let carried: Vec<Touch> = o.against_disc(p, r).into_iter().filter(|t| t.share > 0.0 && t.depth > 0.0).collect();
        assert_eq!(carried.len(), 2, "{carried:?}");
        assert!((carried[0].depth - carried[1].depth).abs() < 1e-12);
        assert!((carried[0].normal.x + carried[1].normal.x).abs() < 1e-12);
        // A point 0.05 inside the bottom side.
        let t: Vec<Touch> = o
            .against_disc(DVec2::new(0.7, 0.05), 0.0)
            .into_iter()
            .filter(|t| t.share > 0.0)
            .collect();
        assert_eq!(t.len(), 1);
        assert!((t[0].depth - 0.05).abs() < 1e-12 && (t[0].normal - DVec2::new(0.0, -1.0)).length() < 1e-12);
    }

    /// A flat face under the stadium touches the lowest point of the arc
    /// it faces, or both corners of a parallel side.
    #[test]
    fn a_flat_face_finds_the_lowest_points() {
        let s = Outline::new(&stadium()).unwrap();
        // Face below, normal +Y, slightly tilted: the lowest point is on an arc.
        let n = unit(FRAC_PI_2 + 0.3);
        let touches = s.against_face(DVec2::new(0.0, -0.99), n);
        let carried: Vec<&Touch> = touches.iter().filter(|t| t.share > 0.0).collect();
        assert_eq!(carried.len(), 1, "{touches:?}");
        assert!((carried[0].point - (DVec2::new(1.0, 0.0) - n)).length() < 1e-12);
        // Square face: a side parallel to it rests on both corners.
        let r = Outline::new(&rectangle()).unwrap();
        let carried: Vec<Touch> = r
            .against_face(DVec2::new(0.0, 0.01), DVec2::Y)
            .into_iter()
            .filter(|t| t.share > 0.0 && t.depth > 0.0)
            .collect();
        assert_eq!(carried.len(), 2);
        assert!(carried.iter().all(|t| (t.depth - 0.01).abs() < 1e-12));
    }

    #[test]
    fn segments_come_from_a_sketch() {
        let mut sketch = Sketch::new();
        let l = sketch.add_line(0.0, 0.0, 2.0, 0.0);
        let a = sketch.add_arc(1.0, 0.0, 1.0, 0.0, PI);
        let line = ProfileSegment::from_sketch(&sketch, l);
        let arc = ProfileSegment::from_sketch(&sketch, a);
        assert_eq!(line, ProfileSegment::line(DVec2::ZERO, DVec2::new(2.0, 0.0)));
        assert_eq!(arc, ProfileSegment::arc(DVec2::new(1.0, 0.0), 1.0, 0.0, PI));
        // A half disc: the line and the arc close.
        let o = Outline::new(&[line, arc]).unwrap();
        assert!(o.contains(DVec2::new(1.0, 0.5)));
    }
}
