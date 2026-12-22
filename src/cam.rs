//! Cam profiles, the outline of [`crate::ContactGeometry::Profile`]: a
//! closed curve in a marker's XY plane, drawn with the sketch curves of
//! gcs (<https://github.com/cad-rs/gcs>): lines, arcs, ellipse arcs,
//! splines (NURBS) and offset curves, or one closed curve by itself (a
//! circle, an ellipse, a closed spline). The outline is extruded along the
//! marker's Z without end, as the planar cam of a planar mechanism.
//!
//! A profile is a list of [`ProfileSegment`]s, gcs's entity kind with its
//! parameters (and a spline's knots, an offset's curve).
//! [`ProfileSegment::from_sketch`] takes them straight from a gcs sketch, so
//! a cam drawn and solved there is the cam that touches here. The segments
//! go round the outline in order, each meeting the next end to end, either
//! way round. The material is the region they enclose.
//!
//! This module is the profile's plane geometry: the outline oriented
//! counter-clockwise, whether a point is inside it, and the contact
//! candidates against a disc (a knife edge or a roller), against a line (a
//! flat face) and against another profile. Each candidate belongs to one
//! feature of the outline: a segment's interior or a corner between two
//! segments.
//! - **Inside**: a point is inside the material when it lies against the
//!   outward normal at the outline's nearest point to it. At a corner that
//!   normal is both segments' together, which tells a convex corner (the
//!   point outside) from a concave one (inside).
//! - **Against a disc**, a feature carries force only where the disc's
//!   centre lies in its own region: a segment where its nearest point is
//!   inside the segment, a corner where it is the nearest point of both
//!   segments meeting there. A smooth join therefore hands the contact on
//!   without counting it twice. A roller in a concave notch presses on both
//!   flanks. A centre that has passed inside the material is pushed out
//!   through the nearest point of the outline.
//! - **Against a flat face**, the candidates are the corners and each
//!   segment's lowest point (a convex arc's or a curve's), and each carries
//!   force where it is a lowest point of the outline along the face's
//!   normal.
//!
//! - **Against another profile** in a parallel plane (a Geneva wheel and
//!   its pin, a ratchet and its pawl, gear teeth), the other's outline is
//!   carried into this one's plane, turned over where the two markers face
//!   opposite ways. A small tilt between the planes, as a derivative's step
//!   makes one, projects it there, which changes the contact to second
//!   order. The candidates, in a fixed order:
//!   - each corner of either outline against the other outline, pushed
//!     out through the other's nearest point. A corner carries where it
//!     faces the push: it is convex, and the push comes from between its
//!     two pieces' outward normals. A convex corner between two lines
//!     pressed on a line carries however its faces lie: two lines meet only
//!     at corners, so a face pressed flat, or tipped into the other, is
//!     carried by the corners at its ends. Where two corners meet, the first
//!     outline's carries;
//!   - each pair of pieces, one from each outline (but two lines, or two
//!     concave arcs, which never face each other): where the two come
//!     closest along a common normal, their outward normals opposite there.
//!     Lines, arcs and circles meet in closed form; a curve is searched
//!     over its places, as for its nearest point, and a curve against a
//!     curve near its place lying deepest in the other. Pieces farther
//!     apart than a piece's size are not searched, and carry nothing. A pair carries where both
//!     points lie within their pieces, and, when they overlap, where each
//!     point lies inside the other outline with the other piece its nearest
//!     feature there: an outline pressed into another is pushed out through
//!     the nearest side, never across it. A pair that does not carry
//!     reports no overlap.
//!
//!   The integrator's contact-event control watches one depth for the
//!   contact: the deepest of the corners and the carrying pairs, which is
//!   continuous where one feature hands the contact on to the next.
//!
//! A candidate outside its region reports its geometric overlap without
//! force (share 0), so every candidate's overlap stays continuous for the
//! integrator's contact-event control.
//!
//! Lines, arcs and circles are worked out here in closed form. Every other
//! curve is gcs's ([`gcs::curves::Curve`]), evaluated by the code gcs
//! solves it with:
//! - its nearest point to a disc's centre, and its lowest point along a
//!   face's normal, are found as gcs's `nearest` and `extremes` find them,
//!   from 64 places a piece of it (a spline's pieces), then closed in on
//!   to rounding: global to that sampling, so a hollow narrower than the
//!   places are apart can be missed. The places' points and directions are
//!   worked out once, with the outline, and Newton's steps close in;
//! - an outline is built once for a run of force evaluations, not at each
//!   (`Outline::shared`);
//! - a segment touches a disc, and a face, at one place at a time: draw a
//!   curve that would touch at two places at once (a wavy spline under a
//!   face, a notch a roller sits in) as two segments;
//! - an offset that turns back on itself (a curve bent tighter than its
//!   distance) is not a cam's outline, and nothing here cuts its loop off.

mod pair;

pub(crate) use pair::Map2;

use std::cell::RefCell;
use std::f64::consts::TAU;
use std::rc::Rc;

use glam::DVec2;
use gcs::curves::{Curve, Jet};
use gcs::{EntityId, EntityKind, Sketch, Spline};
use serde::{Deserialize, Serialize};

/// The endpoints of consecutive segments must meet to this fraction of the
/// outline's size.
const JOIN_TOL: f64 = 1.0e-9;

/// One curve of a cam profile: gcs's entity kind and its parameters, in the
/// profile marker's XY plane (m, rad), as gcs lays them out:
/// - a line: `[x1, y1, x2, y2]`;
/// - an arc: `[cx, cy, r, start_angle, end_angle]`, counter-clockwise from
///   start to end;
/// - a circle: `[cx, cy, r]`, alone as the whole profile;
/// - an ellipse: `[cx, cy, mx, my, b]`, its centre, the end of its major
///   axis and its minor radius, alone as the whole profile. Its points are
///   `C(t) = c + |m − c|·cos t·u + b·sin t·v`, `u` towards `m` and `v` a
///   quarter turn counter-clockwise from it;
/// - an ellipse arc: as the ellipse, then the parameters `t` it runs
///   between, counter-clockwise from the first;
/// - a spline: its control points `[x0, y0, x1, y1, …]`, its degree, knots
///   and weights in [`ProfileSegment::spline`]; a closed one may be the
///   whole profile;
/// - an offset: `[distance, start, end]`, the curve
///   [`ProfileSegment::of`] at that distance to its left as it runs,
///   between those of its parameters.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProfileSegment {
    pub kind: EntityKind,
    pub params: Vec<f64>,
    /// A spline's degree, knots and weights; `None` for any other kind.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spline: Option<Spline>,
    /// The curve an offset is of, which is no offset; `None` for any other
    /// kind.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub of: Option<Box<ProfileSegment>>,
}

impl ProfileSegment {
    fn plain(kind: EntityKind, params: Vec<f64>) -> Self {
        Self {
            kind,
            params,
            spline: None,
            of: None,
        }
    }

    /// Sketch entity `id` as a profile segment: its kind and its current
    /// parameters, solved or not, and for a spline or an offset the rest of
    /// what gcs's curve holds ([`Sketch::curve`]).
    pub fn from_sketch(sketch: &Sketch, id: EntityId) -> Self {
        match sketch.curve(id) {
            Some(curve) => Self::from_curve(&curve),
            None => Self::plain(sketch.entities[id].kind, sketch.entity_params(id).to_vec()),
        }
    }

    /// A curve of gcs's as a profile segment.
    pub fn from_curve(curve: &Curve) -> Self {
        Self {
            kind: curve.kind(),
            params: curve.params().to_vec(),
            spline: curve.spline().cloned(),
            of: curve.offset().map(|(_, of)| Box::new(Self::from_curve(&of))),
        }
    }

    pub fn line(from: DVec2, to: DVec2) -> Self {
        Self::plain(EntityKind::Line, vec![from.x, from.y, to.x, to.y])
    }

    /// The arc of radius `r` about `center` from `start` to `end`
    /// (radians), counter-clockwise.
    pub fn arc(center: DVec2, r: f64, start: f64, end: f64) -> Self {
        Self::plain(EntityKind::Arc, vec![center.x, center.y, r, start, end])
    }

    pub fn circle(center: DVec2, r: f64) -> Self {
        Self::plain(EntityKind::Circle, vec![center.x, center.y, r])
    }

    /// The ellipse about `center` whose major axis ends at `major_end`,
    /// with the minor radius `minor`.
    pub fn ellipse(center: DVec2, major_end: DVec2, minor: f64) -> Self {
        Self::plain(
            EntityKind::Ellipse,
            vec![center.x, center.y, major_end.x, major_end.y, minor],
        )
    }

    /// The piece of that ellipse from its parameter `start` counter-clockwise
    /// to `end`.
    pub fn ellipse_arc(center: DVec2, major_end: DVec2, minor: f64, start: f64, end: f64) -> Self {
        Self::plain(
            EntityKind::EllipseArc,
            vec![center.x, center.y, major_end.x, major_end.y, minor, start, end],
        )
    }

    /// The spline (a NURBS) `spline` over `control_points`.
    pub fn spline(spline: Spline, control_points: &[DVec2]) -> Self {
        Self {
            kind: EntityKind::Spline,
            params: control_points.iter().flat_map(|p| p.to_array()).collect(),
            spline: Some(spline),
            of: None,
        }
    }

    /// The curve `of` at `distance` to its left as it runs, all along it,
    /// as gcs draws one ([`Sketch::add_offset_curve`]): inward of a curve
    /// that runs counter-clockwise round the material, outward with a
    /// negative distance. A curve gcs cannot draw gives an offset whose
    /// ends are not numbers, which the profile refuses.
    pub fn offset(of: ProfileSegment, distance: f64) -> Self {
        let mut sketch = Sketch::new();
        match of.draw(&mut sketch) {
            Ok(id) if of.kind != EntityKind::Offset => {
                let offset = sketch.add_offset_curve(id, distance);
                Self::from_sketch(&sketch, offset)
            }
            _ => Self {
                kind: EntityKind::Offset,
                params: vec![distance, f64::NAN, f64::NAN],
                spline: None,
                of: Some(Box::new(of)),
            },
        }
    }

    /// The segment as a curve of gcs's, or what is wrong with it.
    pub fn curve(&self) -> Result<Curve, &'static str> {
        let mut sketch = Sketch::new();
        let id = self.draw(&mut sketch)?;
        sketch.curve(id).ok_or("a cam profile is made of gcs's curves")
    }

    /// Whether it carries a spline's knots, and the curve an offset is of,
    /// when it is one and only then.
    fn fields_fit(&self) -> Result<(), &'static str> {
        if self.spline.is_some() != (self.kind == EntityKind::Spline) {
            return Err("a cam profile segment has a spline's knots when it is a spline, and only then");
        }
        if self.of.is_some() != (self.kind == EntityKind::Offset) {
            return Err("a cam profile segment is of another curve when it is an offset, and only then");
        }
        Ok(())
    }

    /// Draw the segment in `sketch`: its entity there.
    fn draw(&self, sketch: &mut Sketch) -> Result<EntityId, &'static str> {
        let p = &self.params;
        if !p.iter().all(|v| v.is_finite()) {
            return Err("a cam profile segment has non-finite numbers");
        }
        self.fields_fit()?;
        let count = |n: usize| {
            if p.len() == n {
                Ok(())
            } else {
                Err("a cam profile segment has gcs's parameters for its kind")
            }
        };
        let ellipse = || {
            if p[4] > 0.0 && (p[2], p[3]) != (p[0], p[1]) {
                Ok(())
            } else {
                Err("a cam profile's ellipse needs a major axis and a positive minor radius")
            }
        };
        Ok(match self.kind {
            EntityKind::Line => {
                count(4)?;
                sketch.add_line(p[0], p[1], p[2], p[3])
            }
            EntityKind::Arc => {
                count(5)?;
                sketch.add_arc(p[0], p[1], p[2], p[3], p[4])
            }
            EntityKind::Circle => {
                count(3)?;
                sketch.add_circle(p[0], p[1], p[2])
            }
            EntityKind::Ellipse => {
                count(5)?;
                ellipse()?;
                sketch.add_ellipse((p[0], p[1]), (p[2], p[3]), p[4])
            }
            EntityKind::EllipseArc => {
                count(7)?;
                ellipse()?;
                sketch.add_ellipse_arc((p[0], p[1]), (p[2], p[3]), p[4], p[5], p[6])
            }
            EntityKind::Spline => {
                let spline = self.spline.as_ref().expect("a spline's knots");
                if !p.len().is_multiple_of(2) {
                    return Err("a cam profile's spline has an x and a y for each control point");
                }
                let points: Vec<DVec2> = p.chunks(2).map(|c| DVec2::new(c[0], c[1])).collect();
                if let Some(defect) = spline_defect(spline, points.len()) {
                    return Err(defect);
                }
                sketch.add_nurbs(spline.clone(), &points)
            }
            EntityKind::Offset => {
                count(3)?;
                let of = self.of.as_deref().expect("an offset's curve");
                if of.kind == EntityKind::Offset {
                    return Err("an offset in a cam profile is of a curve that is no offset");
                }
                let base = of.draw(sketch)?;
                let id = sketch.add_offset_curve(base, p[0]);
                let mut all = sketch.params_snapshot();
                let at = sketch.entities[id].param_start;
                all[at..at + 3].copy_from_slice(p);
                sketch.set_params(all);
                id
            }
            _ => {
                return Err("a cam profile is made of gcs's curves: lines, arcs, ellipse arcs, splines and \
                            offsets, or one closed curve")
            }
        })
    }
}

/// What gcs would refuse in a spline over `count` control points (as
/// `Sketch::add_nurbs` checks it), before it is drawn.
fn spline_defect(s: &Spline, count: usize) -> Option<&'static str> {
    let (p, u) = (s.degree, &s.knots);
    if p == 0 || count <= p {
        return Some("a cam profile's spline needs a degree of at least one, and more control points than that");
    }
    if u.len() != count + p + 1 {
        return Some("a cam profile's spline needs one knot more than its control points and its degree");
    }
    if !u.windows(2).all(|w| w[0] <= w[1]) || !u.iter().all(|k| k.is_finite()) {
        return Some("a cam profile's spline needs its knots finite and in ascending order");
    }
    if !(0..count).all(|i| u[i] < u[i + p + 1]) {
        return Some("a cam profile's spline has a knot too often: a control point is in no piece of it");
    }
    if !(s.weights.is_empty() || s.weights.len() == count) || !s.weights.iter().all(|w| w.is_finite() && *w > 0.0) {
        return Some("a cam profile's spline needs a positive weight for each control point, or none");
    }
    None
}

/// A piece of the oriented outline.
#[derive(Debug, Clone)]
enum Piece {
    Line { a: DVec2, b: DVec2 },
    /// Centre, radius, the angle travel starts at and the signed angle
    /// travelled (counter-clockwise positive).
    Arc { c: DVec2, r: f64, start: f64, sweep: f64 },
    Circle { c: DVec2, r: f64 },
    /// Any other curve of gcs's, travelled from its parameter `from` to
    /// `to` (either way round: its whole range); `closed` when it closes
    /// on itself, the whole outline; with its [`places`].
    Curve {
        curve: Box<Curve>,
        from: f64,
        to: f64,
        closed: bool,
        places: Rc<[Place]>,
    },
}

/// A curve where it is looked at: its parameter, point and derivative.
#[derive(Debug, Clone, Copy)]
struct Place {
    t: f64,
    point: DVec2,
    d1: DVec2,
}

/// How many places each piece of a curve is looked at in, as gcs looks
/// ([`Curve::nearest`], [`Curve::extremes`]).
const PLACES: usize = 64;

/// Most of the steps closing in on a place (Newton's, or the false
/// position's in the pair module).
const CLOSING_STEPS: usize = 100;

/// A curve's places: [`PLACES`] spread evenly over each of its pieces, the
/// breaks among them, its end last; ascending.
fn places(curve: &Curve) -> Rc<[Place]> {
    let breaks = curve.breaks();
    let mut out = Vec::with_capacity(PLACES * breaks.len());
    let mut at = |t: f64| {
        let jet = curve.at(t);
        out.push(Place {
            t,
            point: jet.point,
            d1: jet.d1,
        });
    };
    for w in breaks.windows(2) {
        (0..PLACES).for_each(|k| at(w[0] + (w[1] - w[0]) * k as f64 / PLACES as f64));
    }
    at(*breaks.last().expect("a curve's range has ends"));
    out.into()
}

/// Where `f` (a value and its slope, from the curve's jet) rises through
/// nothing between `lo` and `hi` (`f(lo) ≤ 0 ≤ f(hi)`), to rounding:
/// Newton's steps, kept in the bracket by halving it where one would leave.
fn rise(curve: &Curve, mut lo: f64, mut hi: f64, f: impl Fn(&Jet) -> (f64, f64)) -> f64 {
    let mut t = 0.5 * (lo + hi);
    for _ in 0..CLOSING_STEPS {
        let (value, slope) = f(&curve.at(t));
        if value < 0.0 {
            lo = t;
        } else if value > 0.0 {
            hi = t;
        } else {
            return t;
        }
        let newton = t - value / slope;
        let next = if newton > lo && newton < hi { newton } else { 0.5 * (lo + hi) };
        if (next - t).abs() <= 2.0 * f64::EPSILON * t.abs().max(1.0) {
            return next;
        }
        t = next;
    }
    t
}

/// The parameter of the curve's nearest point to `p`, as gcs's `nearest`
/// finds it: the nearest of its ends and of every low of the distance
/// between two places, where `(C − p)·C′` rises through nothing.
fn nearest_on(curve: &Curve, places: &[Place], p: DVec2) -> f64 {
    let grows = |at: &Place| (at.point - p).dot(at.d1);
    let distance = |t: f64| (curve.at(t).point - p).length_squared();
    let (start, end) = (places[0].t, places[places.len() - 1].t);
    places
        .windows(2)
        .filter(|w| grows(&w[0]) <= 0.0 && grows(&w[1]) >= 0.0)
        .map(|w| rise(curve, w[0].t, w[1].t, |j| ((j.point - p).dot(j.d1), j.d1.length_squared() + (j.point - p).dot(j.d2))))
        .chain([start, end])
        .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))
        .expect("a curve has ends")
}

/// The right-hand normal of a direction of travel: outward, with the
/// material on the left.
fn right(t: DVec2) -> DVec2 {
    DVec2::new(t.y, -t.x)
}

/// A curve's direction of travel at `t`, unit, when it runs from `from` to
/// `to`.
fn travel(curve: &Curve, from: f64, to: f64, t: f64) -> DVec2 {
    let sign = if to >= from { 1.0 } else { -1.0 };
    (sign * curve.at(t).d1).normalize_or_zero()
}

/// `½∫(x·y′ − y·x′) dt` over a curve's range, ascending: Gauss–Legendre
/// at five points on four parts of each of its pieces (exact for an
/// ellipse and a polyline; the outline needs only its sign and size).
fn curve_area(curve: &Curve) -> f64 {
    const NODES: [(f64, f64); 5] = [
        (0.0, 0.568_888_888_888_888_9),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    const PARTS: usize = 4;
    let mut sum = 0.0;
    for w in curve.breaks().windows(2) {
        let h = (w[1] - w[0]) / PARTS as f64;
        for k in 0..PARTS {
            let mid = w[0] + (k as f64 + 0.5) * h;
            for (x, weight) in NODES {
                let jet = curve.at(mid + 0.5 * h * x);
                sum += weight * 0.5 * h * jet.point.perp_dot(jet.d1);
            }
        }
    }
    0.5 * sum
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
            Piece::Curve { ref curve, from, .. } => curve.at(from).point,
        }
    }

    fn end(&self) -> DVec2 {
        match *self {
            Piece::Line { b, .. } => b,
            Piece::Arc { c, r, start, sweep } => c + r * unit(start + sweep),
            Piece::Circle { c, r } => c + r * DVec2::X,
            Piece::Curve { ref curve, to, .. } => curve.at(to).point,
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
            Piece::Curve {
                curve,
                from,
                to,
                closed,
                places,
            } => Piece::Curve {
                curve,
                from: to,
                to: from,
                closed,
                places,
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
            Piece::Curve { ref curve, from, to, .. } => {
                (travel(curve, from, to, from), travel(curve, from, to, to))
            }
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
            Piece::Curve { ref curve, from, to, .. } => {
                let area = curve_area(curve);
                if to >= from {
                    area
                } else {
                    -area
                }
            }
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
            Piece::Line { .. } | Piece::Curve { .. } => false,
        }
    }

    /// The piece's nearest point to `p`, and the outward normal there (at
    /// an end, the piece's own there).
    fn locate(&self, p: DVec2) -> (Nearest, DVec2) {
        match *self {
            Piece::Line { a, b } => {
                let d = b - a;
                let t = (p - a).dot(d) / d.length_squared();
                let near = if t <= 0.0 {
                    Nearest::Start
                } else if t >= 1.0 {
                    Nearest::End
                } else {
                    Nearest::Inside(a + t * d)
                };
                (near, right(d.normalize()))
            }
            Piece::Arc { c, r, .. } | Piece::Circle { c, r } => {
                let rel = p - c;
                let near = if rel.length_squared() > 0.0 && self.spans(rel.y.atan2(rel.x)) {
                    Nearest::Inside(c + r * rel.normalize())
                } else if matches!(self, Piece::Circle { .. }) {
                    Nearest::Inside(c + r * DVec2::X)
                } else if p.distance_squared(self.start()) <= p.distance_squared(self.end()) {
                    Nearest::Start
                } else {
                    Nearest::End
                };
                let q = match near {
                    Nearest::Inside(q) => q,
                    Nearest::Start => self.start(),
                    Nearest::End => self.end(),
                };
                // Material on the left: outward from the centre, unless
                // the arc runs clockwise (a concave one).
                let sign = if let Piece::Arc { sweep, .. } = *self { sweep.signum() } else { 1.0 };
                (near, sign * (q - c).normalize())
            }
            Piece::Curve {
                ref curve,
                from,
                to,
                closed,
                ref places,
            } => {
                let t = nearest_on(curve, places, p);
                let near = if !closed && t == from {
                    Nearest::Start
                } else if !closed && t == to {
                    Nearest::End
                } else {
                    Nearest::Inside(curve.at(t).point)
                };
                (near, right(travel(curve, from, to, t)))
            }
        }
    }

    /// A curve's lowest point along `n` from `o`, and whether a face there
    /// carries it: a place within the curve where it runs across `n`, its
    /// outside facing against `n`. The lowest of its ends and of every
    /// low of its height between two places, where `C′·n` rises through
    /// nothing (the lows among gcs's `extremes`).
    fn lowest(curve: &Curve, places: &[Place], from: f64, to: f64, closed: bool, o: DVec2, n: DVec2) -> (DVec2, bool) {
        let height = |t: f64| (curve.at(t).point - o).dot(n);
        let t = places
            .windows(2)
            .filter(|w| w[0].d1.dot(n) < 0.0 && w[1].d1.dot(n) >= 0.0)
            .map(|w| rise(curve, w[0].t, w[1].t, |j| (j.d1.dot(n), j.d2.dot(n))))
            .chain([from, to])
            .min_by(|a, b| height(*a).total_cmp(&height(*b)))
            .expect("a curve has ends");
        let within = interior(t, (from, to, closed));
        let facing = right(travel(curve, from, to, t)).dot(n) < 0.0;
        (curve.at(t).point, within && facing)
    }
}

/// A profile's outline: its pieces end to end, counter-clockwise; its
/// corners (`Outline::corner`) and a circle round each piece, worked out
/// once.
#[derive(Debug, Clone)]
pub(crate) struct Outline {
    pieces: Vec<Piece>,
    corners: Vec<(DVec2, DVec2, DVec2)>,
    bounds: Vec<(DVec2, f64)>,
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

impl Touch {
    /// A candidate, carrying the contact or only reporting its overlap.
    fn new(point: DVec2, normal: DVec2, depth: f64, carries: bool) -> Self {
        Self {
            point,
            normal,
            depth,
            share: if carries { 1.0 } else { 0.0 },
        }
    }
}

/// Whether a curve piece's parameter `t` lies inside it: anywhere on a
/// closed curve, short of its ends on an open one.
fn interior(t: f64, (from, to, closed): (f64, f64, bool)) -> bool {
    closed || (t != from && t != to)
}

thread_local! {
    /// The outlines last built on this thread, the newest last: a run
    /// evaluates the same profiles again and again, and a curve's places
    /// cost more to work out than an evaluation.
    static BUILT: RefCell<Vec<(Vec<ProfileSegment>, Rc<Outline>)>> = const { RefCell::new(Vec::new()) };
}

/// How many outlines [`BUILT`] keeps.
const KEPT: usize = 8;

impl Outline {
    /// The outline of `segments`, built once and shared while it is among
    /// the last few built on this thread.
    pub(crate) fn shared(segments: &[ProfileSegment]) -> Result<Rc<Self>, &'static str> {
        if let Some(outline) = BUILT.with_borrow(|built| {
            built.iter().find(|(s, _)| s.as_slice() == segments).map(|(_, o)| o.clone())
        }) {
            return Ok(outline);
        }
        let outline = Rc::new(Self::new(segments)?);
        BUILT.with_borrow_mut(|built| {
            if built.len() == KEPT {
                built.remove(0);
            }
            built.push((segments.to_vec(), outline.clone()));
        });
        Ok(outline)
    }

    /// The outline of `segments`, or what is wrong with them.
    pub(crate) fn new(segments: &[ProfileSegment]) -> Result<Self, &'static str> {
        let mut pieces = Vec::with_capacity(segments.len());
        for s in segments {
            s.fields_fit()?;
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
                (EntityKind::Line | EntityKind::Arc | EntityKind::Circle, _) => {
                    return Err("a cam profile segment has gcs's parameters for its kind")
                }
                _ => {
                    let curve = s.curve()?;
                    let (from, to) = curve.range();
                    // Closed when its ends meet, as gcs's `is_closed` says,
                    // without its sampling for the curve's size.
                    let (a, b) = (curve.at(from).point, curve.at(to).point);
                    let closed = a.distance(b) <= JOIN_TOL * a.abs().max(b.abs()).max_element().max(1.0);
                    Piece::Curve {
                        closed,
                        places: places(&curve),
                        curve: Box::new(curve),
                        from,
                        to,
                    }
                }
            };
            let degenerate = match piece {
                Piece::Line { a, b } => a == b,
                Piece::Arc { r, .. } | Piece::Circle { r, .. } => r <= 0.0,
                Piece::Curve { from, to, .. } => from == to,
            };
            if !finite || degenerate {
                return Err("a cam profile segment has non-finite numbers, no length or no radius");
            }
            pieces.push(piece);
        }
        match pieces.as_slice() {
            [] => return Err("a cam profile needs at least one segment"),
            [Piece::Circle { .. }] => return Ok(Self::of(pieces)),
            [_] => {}
            many if many
                .iter()
                .any(|p| matches!(p, Piece::Circle { .. } | Piece::Curve { closed: true, .. })) =>
            {
                return Err("a closed curve (a circle, an ellipse, a closed spline) is a cam profile on its own, \
                            not a segment of one");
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
            pieces[0] = pieces[0].clone().reversed();
        }
        for k in 1..n {
            let end = pieces[k - 1].end();
            if meets(pieces[k].end(), end) && !meets(pieces[k].start(), end) {
                pieces[k] = pieces[k].clone().reversed();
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
        Ok(Self::of(pieces))
    }

    /// The outline of its oriented pieces.
    fn of(pieces: Vec<Piece>) -> Self {
        let n = pieces.len();
        let corners = match pieces.as_slice() {
            [Piece::Circle { .. }] | [Piece::Curve { closed: true, .. }] => Vec::new(),
            _ => (0..n)
                .map(|k| {
                    let (before, after) = (&pieces[(k + n - 1) % n], &pieces[k]);
                    (after.start(), -before.tangents().1, after.tangents().0)
                })
                .collect(),
        };
        let bounds = pieces.iter().map(Piece::bound).collect();
        Self {
            pieces,
            corners,
            bounds,
        }
    }

    /// Candidates per outline: one per piece, then one per corner.
    pub(crate) fn candidates(&self) -> usize {
        self.pieces.len() + self.corners()
    }

    /// Its corners, one where each piece starts: none on one closed curve.
    fn corners(&self) -> usize {
        self.corners.len()
    }

    /// Whether `p` is inside the material (see the module notes).
    #[cfg(test)]
    fn contains(&self, p: DVec2) -> bool {
        let located: Vec<(Nearest, DVec2)> = self.pieces.iter().map(|piece| piece.locate(p)).collect();
        self.inside(p, &located)
    }

    /// Whether `p` is inside the material, given each piece's nearest point
    /// to it and the normal there (`located`).
    fn inside(&self, p: DVec2, located: &[(Nearest, DVec2)]) -> bool {
        let within = located.iter().filter_map(|&(near, normal)| match near {
            Nearest::Inside(q) => Some((q, normal)),
            _ => None,
        });
        let corners = (0..self.corners()).map(|k| {
            let (v, back, ahead) = self.corner(k);
            (v, right(ahead - back))
        });
        within
            .chain(corners)
            .min_by(|a, b| p.distance(a.0).total_cmp(&p.distance(b.0)))
            .is_some_and(|(q, normal)| (p - q).dot(normal) < 0.0)
    }

    /// The corner where piece `k` starts: its point and the directions
    /// leaving it along the piece before and the piece after. Its outward
    /// normal is the two pieces' together, `right(ahead − back)`.
    fn corner(&self, k: usize) -> (DVec2, DVec2, DVec2) {
        self.corners[k]
    }

    /// The candidates against a disc of `radius` centred at `p` (a knife
    /// edge at radius 0, a roller): pieces, then corners (see the module
    /// notes). The normal pushes the disc.
    pub(crate) fn against_disc(&self, p: DVec2, radius: f64) -> Vec<Touch> {
        let n = self.pieces.len();
        let located: Vec<(Nearest, DVec2)> = self.pieces.iter().map(|piece| piece.locate(p)).collect();
        let mut out = Vec::with_capacity(self.candidates());
        // (point, own region, outward normal there)
        let mut features: Vec<(DVec2, bool, DVec2)> = Vec::with_capacity(self.candidates());
        for (piece, &(near, outward)) in self.pieces.iter().zip(&located) {
            let (q, own) = match near {
                Nearest::Inside(q) => (q, true),
                Nearest::Start => (piece.start(), false),
                Nearest::End => (piece.end(), false),
            };
            features.push((q, own, outward));
        }
        for k in 0..self.corners() {
            let own = located[k].0 == Nearest::Start && located[(k + n - 1) % n].0 == Nearest::End;
            let (v, back, ahead) = self.corner(k);
            features.push((v, own, right(ahead - back).normalize_or_zero()));
        }
        let inside = self.inside(p, &located);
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
            let (normal, depth, carries) = if inside {
                (-away, radius + d, deepest == Some(i))
            } else {
                (away, radius - d, own)
            };
            out.push(Touch::new(q, normal, depth, carries));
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
                Piece::Line { .. } | Piece::Curve { .. } => false,
            };
            let (q, own) = match *piece {
                Piece::Arc { c, r, .. } | Piece::Circle { c, r } if convex && piece.spans(lowest_dir) => {
                    (c - r * n, true)
                }
                Piece::Curve {
                    ref curve,
                    from,
                    to,
                    closed,
                    ref places,
                } => Piece::lowest(curve, places, from, to, closed, o, n),
                _ => {
                    let (a, b) = (piece.start(), piece.end());
                    (if height(a) <= height(b) { a } else { b }, false)
                }
            };
            out.push(Touch::new(q, n, -height(q), own));
        }
        for k in 0..self.corners() {
            let (v, back, ahead) = self.corner(k);
            let own = back.dot(n) >= 0.0 && ahead.dot(n) >= 0.0;
            out.push(Touch::new(v, n, -height(v), own));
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
        let point = ProfileSegment::plain(EntityKind::Point, vec![0.0, 0.0]);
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

    /// An ellipse's area by its pieces' quadrature, a closed spline listed
    /// clockwise turned round, and inside told from outside right at the
    /// outline: 1e-9 under and over the ellipse's top, where a ray's two
    /// crossings would lie 2e-5 apart.
    #[test]
    fn curve_outlines_orient_and_tell_inside() {
        let (a, b) = (2.0, 1.0);
        let e = Outline::new(&[ProfileSegment::ellipse(DVec2::ZERO, DVec2::new(a, 0.0), b)]).unwrap();
        assert_eq!(e.candidates(), 1);
        let area: f64 = e.pieces.iter().map(Piece::area).sum();
        assert!((area - PI * a * b).abs() < 1e-12, "{area}");
        for (p, inside) in [
            (DVec2::new(0.0, b - 1e-9), true),
            (DVec2::new(0.0, b + 1e-9), false),
            (DVec2::new(0.3, -0.2), true),
            (DVec2::new(a + 0.1, 0.0), false),
            (DVec2::new(-a + 1e-9, 0.0), true),
        ] {
            assert_eq!(e.contains(p), inside, "{p:?}");
        }
        // A square as a closed degree-1 spline, clockwise.
        let square = [(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0), (0.0, 0.0)].map(|(x, y)| DVec2::new(x, y));
        let spline = Spline {
            degree: 1,
            knots: vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0],
            weights: Vec::new(),
        };
        let s = Outline::new(&[ProfileSegment::spline(spline, &square)]).unwrap();
        let area: f64 = s.pieces.iter().map(Piece::area).sum();
        assert!((area - 1.0).abs() < 1e-12, "{area}");
        assert!(s.contains(DVec2::new(0.5, 1.0 - 1e-9)) && !s.contains(DVec2::new(0.5, 1.0 + 1e-9)));
        // Half an ellipse closed by its major axis: the corners count.
        let half = [
            ProfileSegment::ellipse_arc(DVec2::ZERO, DVec2::new(a, 0.0), b, 0.0, PI),
            ProfileSegment::line(DVec2::new(-a, 0.0), DVec2::new(a, 0.0)),
        ];
        let h = Outline::new(&half).unwrap();
        assert_eq!(h.candidates(), 4);
        assert!(h.contains(DVec2::new(0.5, 1e-9)) && !h.contains(DVec2::new(0.5, -1e-9)));
        assert!(!h.contains(DVec2::new(a + 1e-3, -1e-3)) && h.contains(DVec2::new(a - 1e-3, 1e-4)));
    }

    /// A face under the half ellipse rests on the line's two corners; a
    /// face tilted against its arc rests on the arc's lowest point along
    /// the face's normal, `−√(a²n_x² + b²n_y²)·…` from the centre, alone.
    #[test]
    fn a_flat_face_finds_a_curve_s_lowest_point() {
        let (a, b) = (2.0, 1.0);
        let half = [
            ProfileSegment::ellipse_arc(DVec2::ZERO, DVec2::new(a, 0.0), b, 0.0, PI),
            ProfileSegment::line(DVec2::new(-a, 0.0), DVec2::new(a, 0.0)),
        ];
        let h = Outline::new(&half).unwrap();
        let carried: Vec<Touch> = h
            .against_face(DVec2::new(0.0, 0.01), DVec2::Y)
            .into_iter()
            .filter(|t| t.share > 0.0 && t.depth > 0.0)
            .collect();
        assert_eq!(carried.len(), 2, "{carried:?}");
        // Above it, looking down along −n: the arc's point where its
        // outward normal is n.
        let n = unit(-FRAC_PI_2 + 0.4);
        let (t_star, support) = {
            let t = (b * -n.y).atan2(a * -n.x);
            (t, (a * a * n.x * n.x + b * b * n.y * n.y).sqrt())
        };
        let lowest = DVec2::new(a * t_star.cos(), b * t_star.sin());
        let o = -n * (support - 0.01);
        let touches = h.against_face(o, n);
        let carried: Vec<&Touch> = touches.iter().filter(|t| t.share > 0.0).collect();
        assert_eq!(carried.len(), 1, "{touches:?}");
        assert!((carried[0].point - lowest).length() < 1e-12, "{:?} vs {lowest:?}", carried[0].point);
        assert!((carried[0].depth - 0.01).abs() < 1e-12, "{}", carried[0].depth);
    }

    /// The search over the places found once agrees with gcs's own
    /// `nearest` and `extremes`, for points all round a rational spline, an
    /// ellipse arc and an offset of an ellipse.
    #[test]
    fn the_places_search_as_gcs_does() {
        let h = 0.5_f64.sqrt();
        let square = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (-1.0, 1.0), (-1.0, 0.0), (-1.0, -1.0), (0.0, -1.0), (1.0, -1.0), (1.0, 0.0)];
        let circle = Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0],
            weights: vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0],
        };
        let points: Vec<DVec2> = square.iter().map(|&(x, y)| DVec2::new(x, y)).collect();
        let ellipse = ProfileSegment::ellipse(DVec2::new(0.2, -0.1), DVec2::new(1.5, 0.4), 0.7);
        for segment in [
            ProfileSegment::spline(circle, &points),
            ProfileSegment::ellipse_arc(DVec2::ZERO, DVec2::new(2.0, 0.0), 1.0, -0.5, 2.5),
            ProfileSegment::offset(ellipse, -0.3),
        ] {
            let curve = segment.curve().unwrap();
            let all = places(&curve);
            let (from, to) = curve.range();
            for k in 0..200 {
                let angle = k as f64 * 0.731;
                let p = (0.5 + 2.5 * (k % 7) as f64 / 7.0) * unit(angle);
                let ours = (curve.at(nearest_on(&curve, &all, p)).point - p).length();
                let theirs = (curve.at(curve.nearest(p)).point - p).length();
                assert!((ours - theirs).abs() <= 1e-14, "{:?} at {p:?}: {ours} vs {theirs}", segment.kind);
                let n = unit(angle + 0.2);
                let height = |t: f64| curve.at(t).point.dot(n);
                let (low, _) = Piece::lowest(&curve, &all, from, to, false, DVec2::ZERO, n);
                let theirs = curve
                    .extremes(n)
                    .into_iter()
                    .chain([from, to])
                    .map(height)
                    .fold(f64::INFINITY, f64::min);
                assert!((low.dot(n) - theirs).abs() <= 1e-14, "{:?} along {n:?}", segment.kind);
            }
        }
    }

    /// An outline is shared while it is among the last few built, and built
    /// again once it is not.
    #[test]
    fn outlines_are_shared() {
        let a = Outline::shared(&rectangle()).unwrap();
        assert!(Rc::ptr_eq(&a, &Outline::shared(&rectangle()).unwrap()));
        for k in 0..KEPT {
            Outline::shared(&[ProfileSegment::circle(DVec2::ZERO, 1.0 + k as f64)]).unwrap();
        }
        assert!(!Rc::ptr_eq(&a, &Outline::shared(&rectangle()).unwrap()));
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
