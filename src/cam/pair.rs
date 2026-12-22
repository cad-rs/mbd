//! A cam profile against another in a parallel plane: the contact of two
//! planar outlines (the parent module's notes, "Against another profile").
//!
//! Both outlines are taken in the first one's plane: the second one's
//! pieces are carried there by a map of the plane ([`Map2`]: a turn, and a
//! reflection when the two profiles' markers face opposite ways).
//! The candidates and when each carries are in those notes.

use gcs::curves::Curve;
use glam::DVec2;

use super::{
    nearest_on, right, rise, travel, unit, Nearest, Outline, Piece, Place, Touch, CLOSING_STEPS,
};

/// A map of the plane, `x ↦ o + x.x·ex + x.y·ey`: for two profiles in
/// parallel planes `ex`, `ey` are orthonormal (a turn, or a turn and a
/// reflection); a tilt between the planes, as a derivative's step makes
/// one, shortens them by the tilt's cosine.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Map2 {
    ex: DVec2,
    ey: DVec2,
    o: DVec2,
}

impl Map2 {
    /// The map taking `(1, 0)`, `(0, 1)` and the origin to `ex`, `ey` and
    /// `o`.
    pub(crate) fn new(ex: DVec2, ey: DVec2, o: DVec2) -> Self {
        Self { ex, ey, o }
    }

    fn point(&self, p: DVec2) -> DVec2 {
        self.o + p.x * self.ex + p.y * self.ey
    }

    fn vector(&self, v: DVec2) -> DVec2 {
        v.x * self.ex + v.y * self.ey
    }

    /// How much the map scales areas, negative where it reflects.
    pub(crate) fn determinant(&self) -> f64 {
        self.ex.perp_dot(self.ey)
    }

    /// The inverse map.
    fn inverse(&self) -> Self {
        let det = self.determinant();
        let ex = DVec2::new(self.ey.y, -self.ex.y) / det;
        let ey = DVec2::new(-self.ey.x, self.ex.x) / det;
        Self {
            ex,
            ey,
            o: -(self.o.x * ex + self.o.y * ey),
        }
    }

    /// Whether the map reflects: it turns a counter-clockwise outline
    /// clockwise.
    fn mirrors(&self) -> bool {
        self.determinant() < 0.0
    }
}

/// How far outside a corner's normals a push may come from and the corner
/// still face it: rounding (the sine of the angle).
const FACING: f64 = 1.0e-9;

/// Whether a piece is an arc or a circle.
fn round(p: &Piece) -> bool {
    matches!(p, Piece::Arc { .. } | Piece::Circle { .. })
}

/// Whether an arc or a circle bulges out of its material (an arc run
/// counter-clockwise, a circle).
fn convex(p: &Piece) -> bool {
    !matches!(*p, Piece::Arc { sweep, .. } if sweep < 0.0)
}

/// An arc's or a circle's centre and radius.
fn centre(p: &Piece) -> (DVec2, f64) {
    match *p {
        Piece::Arc { c, r, .. } | Piece::Circle { c, r } => (c, r),
        _ => unreachable!("a round piece"),
    }
}

fn angle(v: DVec2) -> f64 {
    v.y.atan2(v.x)
}

/// Whether two pieces, one from each outline, can touch along a common
/// normal: not two lines, nor two concave arcs.
fn paired(a: &Piece, b: &Piece) -> bool {
    match (a, b) {
        (Piece::Line { .. }, Piece::Line { .. }) => false,
        _ if round(a) && round(b) => convex(a) || convex(b),
        _ => true,
    }
}

impl Piece {
    /// A circle round the piece: its centre and radius. A curve's is round
    /// its places, widened by the longest step between two of them.
    pub(super) fn bound(&self) -> (DVec2, f64) {
        let around = |points: &mut dyn Iterator<Item = DVec2>, slack: f64| {
            let (lo, hi) = points.fold(
                (DVec2::splat(f64::INFINITY), DVec2::splat(f64::NEG_INFINITY)),
                |(lo, hi), p| (lo.min(p), hi.max(p)),
            );
            (0.5 * (lo + hi), 0.5 * (hi - lo).length() + slack)
        };
        match *self {
            Piece::Line { a, b } => (0.5 * (a + b), 0.5 * a.distance(b)),
            Piece::Circle { c, r } => (c, r),
            Piece::Arc { c, r, .. } => {
                let quadrants = (0..4)
                    .map(|q| q as f64 * std::f64::consts::FRAC_PI_2)
                    .filter(|angle| self.spans(*angle))
                    .map(|angle| c + r * unit(angle));
                around(
                    &mut [self.start(), self.end()].into_iter().chain(quadrants),
                    0.0,
                )
            }
            Piece::Curve { ref places, .. } => {
                let step = places
                    .windows(2)
                    .map(|w| w[0].point.distance(w[1].point))
                    .fold(0.0, f64::max);
                around(&mut places.iter().map(|p| p.point), step)
            }
        }
    }

    /// A line, an arc or a circle carried by `map`, its material kept on
    /// its left (turned round where the map reflects); `None` for a curve,
    /// which is evaluated where it lies.
    fn mapped(&self, map: &Map2) -> Option<Piece> {
        let piece = match *self {
            Piece::Line { a, b } => Piece::Line {
                a: map.point(a),
                b: map.point(b),
            },
            Piece::Arc { c, r, start, sweep } => Piece::Arc {
                c: map.point(c),
                r,
                start: angle(map.vector(unit(start))),
                sweep: if map.mirrors() { -sweep } else { sweep },
            },
            Piece::Circle { c, r } => Piece::Circle { c: map.point(c), r },
            Piece::Curve { .. } => return None,
        };
        Some(if map.mirrors() {
            piece.reversed()
        } else {
            piece
        })
    }
}

/// Where a piece of one outline and a piece of the other come closest
/// along their common normal.
#[derive(Debug, Clone, Copy)]
struct Meet {
    /// The first piece's point and the second's.
    on_a: DVec2,
    on_b: DVec2,
    /// Unit normal pushing the first piece: the second's outward normal at
    /// its point.
    normal: DVec2,
    /// Overlap along the normal (positive when overlapping).
    depth: f64,
    /// Both points within their pieces, the pieces facing each other there.
    within: bool,
}

impl Meet {
    /// The same meeting seen from the second piece, carried by `map`.
    fn swapped(self, map: &Map2) -> Meet {
        Meet {
            on_a: map.point(self.on_b),
            on_b: map.point(self.on_a),
            normal: -map.vector(self.normal),
            depth: self.depth,
            within: self.within,
        }
    }
}

/// A line from `a` to `b` against an arc or a circle `k`: the round's
/// point whose outward normal is the line's turned round, and its foot on
/// the line. The line is the first piece.
fn line_round(a: DVec2, b: DVec2, k: &Piece) -> Meet {
    let d = b - a;
    let n = right(d.normalize());
    let (c, r) = centre(k);
    let on_k = if convex(k) { c - r * n } else { c + r * n };
    let height = (on_k - a).dot(n);
    let foot = on_k - height * n;
    let t = (foot - a).dot(d) / d.length_squared();
    Meet {
        on_a: foot,
        on_b: on_k,
        normal: -n,
        depth: -height,
        within: t > 0.0 && t < 1.0 && k.spans(angle(on_k - c)),
    }
}

/// Two rounds, the first `k1`: their points on the line of centres.
fn rounds(k1: &Piece, k2: &Piece) -> Meet {
    let ((c1, r1), (c2, r2)) = (centre(k1), centre(k2));
    let d = c2 - c1;
    let l = d.length();
    let u = if l > 0.0 { d / l } else { DVec2::X };
    let (on_a, on_b, normal, depth) = match (convex(k1), convex(k2)) {
        (true, true) => (c1 + r1 * u, c2 - r2 * u, -u, r1 + r2 - l),
        // The first inside the second's hollow, and the other way round.
        (true, false) => (c1 - r1 * u, c2 - r2 * u, u, l + r1 - r2),
        _ => (c1 + r1 * u, c2 + r2 * u, u, l + r2 - r1),
    };
    Meet {
        on_a,
        on_b,
        normal,
        depth,
        within: l > 0.0 && k1.spans(angle(on_a - c1)) && k2.spans(angle(on_b - c2)),
    }
}

/// Two lines, arcs or circles in one frame (not two lines, not two
/// concave arcs).
fn closed_forms(a: &Piece, b: &Piece) -> Meet {
    match (a, b) {
        (Piece::Line { a, b: e }, k) => line_round(*a, *e, k),
        (k, Piece::Line { a, b: e }) => {
            let m = line_round(*a, *e, k);
            Meet {
                on_a: m.on_b,
                on_b: m.on_a,
                normal: -m.normal,
                ..m
            }
        }
        _ => rounds(a, b),
    }
}

/// The parameter of the curve's farthest point from `p`: the farthest of
/// its ends and of every high of the distance between two places, where
/// `(C − p)·C′` falls through nothing.
fn farthest_on(curve: &Curve, places: &[Place], p: DVec2) -> f64 {
    let grows = |at: &Place| (at.point - p).dot(at.d1);
    let distance = |t: f64| (curve.at(t).point - p).length_squared();
    let (start, end) = (places[0].t, places[places.len() - 1].t);
    places
        .windows(2)
        .filter(|w| grows(&w[0]) >= 0.0 && grows(&w[1]) <= 0.0)
        .map(|w| {
            rise(curve, w[0].t, w[1].t, |j| {
                (
                    -(j.point - p).dot(j.d1),
                    -(j.d1.length_squared() + (j.point - p).dot(j.d2)),
                )
            })
        })
        .chain([start, end])
        .max_by(|a, b| distance(*a).total_cmp(&distance(*b)))
        .expect("a curve has ends")
}

/// A curve (the first piece) against a line, an arc or a circle in its
/// own frame.
fn curve_and(
    curve: &Curve,
    places: &[Place],
    (from, to, closed): (f64, f64, bool),
    other: &Piece,
) -> Meet {
    let interior = |t: f64| closed || (t != from && t != to);
    let outward = |t: f64| right(travel(curve, from, to, t));
    match *other {
        Piece::Line { a, b } => {
            let n = right((b - a).normalize());
            let (on_a, facing) = Piece::lowest(curve, places, from, to, closed, a, n);
            let height = (on_a - a).dot(n);
            let foot = on_a - height * n;
            let t = (foot - a).dot(b - a) / (b - a).length_squared();
            Meet {
                on_a,
                on_b: foot,
                normal: n,
                depth: -height,
                within: facing && t > 0.0 && t < 1.0,
            }
        }
        _ => {
            let (c, r) = centre(other);
            let hollow = !convex(other);
            let t = if hollow {
                farthest_on(curve, places, c)
            } else {
                nearest_on(curve, places, c)
            };
            let on_a = curve.at(t).point;
            let l = on_a.distance(c);
            let u = if l > 0.0 { (on_a - c) / l } else { DVec2::X };
            // The round's outward normal at its point pushes the curve.
            let (normal, depth) = if hollow { (-u, l - r) } else { (u, r - l) };
            Meet {
                on_a,
                on_b: c + r * u,
                normal,
                depth,
                within: l > 0.0
                    && interior(t)
                    && outward(t).dot(normal) < 0.0
                    && other.spans(angle(u)),
            }
        }
    }
}

/// The low of a slope that turns from falling to rising between `lo` and
/// `hi` (`slope(lo) < 0 ≤ slope(hi)`): the false position, Illinois's way
/// (the end kept twice running has its value halved), to rounding.
fn low_between(mut lo: f64, mut hi: f64, slope: impl Fn(f64) -> f64) -> f64 {
    let (mut f_lo, mut f_hi) = (slope(lo), slope(hi));
    let mut kept = 0;
    for _ in 0..CLOSING_STEPS {
        if hi - lo <= 4.0 * f64::EPSILON * lo.abs().max(hi.abs()).max(1.0) {
            break;
        }
        let mut x = (lo * f_hi - hi * f_lo) / (f_hi - f_lo);
        if !(x > lo && x < hi) {
            x = 0.5 * (lo + hi);
        }
        let f = slope(x);
        if f == 0.0 {
            return x;
        }
        if f < 0.0 {
            (lo, f_lo) = (x, f);
            if kept == 1 {
                f_hi *= 0.5;
            }
            kept = 1;
        } else {
            (hi, f_hi) = (x, f);
            if kept == -1 {
                f_lo *= 0.5;
            }
            kept = -1;
        }
    }
    0.5 * (lo + hi)
}

/// What [`curves`] probes on the first curve at a parameter: its signed
/// distance to the second (in the second's frame, positive outside), that
/// distance's slope along the parameter, and the second's parameter at the
/// foot.
type Probe<'a> = dyn Fn(f64) -> (f64, f64, f64) + 'a;

/// A curve of the first outline against a curve of the second, which
/// `map` carries into the first's frame: the low of the first curve's
/// signed distance to the second, the foot on the second its nearest
/// point. Near the first curve's place that lies deepest in the second
/// (found every few places, about 64 a curve), the places within a stride
/// of it are probed and the low among them closed in on; where none lies
/// among them, the whole curve is searched.
fn curves(a: CurvePiece, b: CurvePiece, map: &Map2) -> Meet {
    let (curve_a, places_a, (from_a, to_a, closed_a)) = a;
    let (curve_b, places_b, (from_b, to_b, closed_b)) = b;
    let inverse = map.inverse();
    let (lo_a, hi_a) = (places_a[0].t, places_a[places_a.len() - 1].t);
    // A closed curve's parameter, taken round into its range.
    let wrap = |s: f64| {
        if closed_a {
            lo_a + (s - lo_a).rem_euclid(hi_a - lo_a)
        } else {
            s
        }
    };
    let probe = |s: f64| {
        let jet = curve_a.at(wrap(s));
        let x = inverse.point(jet.point);
        let t = nearest_on(curve_b, places_b, x);
        let n = right(travel(curve_b, from_b, to_b, t));
        (
            (x - curve_b.at(t).point).dot(n),
            inverse.vector(jet.d1).dot(n),
            t,
        )
    };
    let (s, (distance, _, t)) =
        windowed(a, b, &inverse, &probe).unwrap_or_else(|| searched(places_a, &probe));
    let s = wrap(s);
    let normal = map.vector(right(travel(curve_b, from_b, to_b, t)));
    let interior_a = closed_a || (s != from_a && s != to_a);
    let interior_b = closed_b || (t != from_b && t != to_b);
    let facing = right(travel(curve_a, from_a, to_a, s)).dot(normal) < 0.0;
    Meet {
        on_a: curve_a.at(s).point,
        on_b: map.point(curve_b.at(t).point),
        normal,
        depth: -distance,
        within: interior_a && interior_b && facing,
    }
}

/// [`curves`]'s low near the first curve's deepest place, or `None` where
/// no low lies within a stride of it (nor an end of the curve).
fn windowed(
    a: CurvePiece,
    b: CurvePiece,
    inverse: &Map2,
    probe: &Probe,
) -> Option<(f64, (f64, f64, f64))> {
    let (_, places_a, (_, _, closed_a)) = a;
    let (_, places_b, (from_b, to_b, _)) = b;
    let n = places_a.len();
    let stride = |count: usize| (count / 64).max(1);
    let (sa, sb) = (stride(n), stride(places_b.len()));
    let sign_b = if to_b >= from_b { 1.0 } else { -1.0 };
    let depth_at = |i: usize| {
        let x = inverse.point(places_a[i].point);
        let pb = places_b
            .iter()
            .step_by(sb)
            .min_by(|p, q| {
                x.distance_squared(p.point)
                    .total_cmp(&x.distance_squared(q.point))
            })
            .expect("a curve has places");
        (x - pb.point).dot(right((sign_b * pb.d1).normalize_or_zero()))
    };
    let deepest = (0..n)
        .step_by(sa)
        .chain([n - 1])
        .map(|i| (depth_at(i), i))
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .expect("a curve has places")
        .1;
    // The parameters within a stride of it, in order: round the seam of a
    // closed curve (its last place is its first), clipped at an open one's
    // ends.
    let period = places_a[n - 1].t - places_a[0].t;
    let span = sa as isize;
    let window: Vec<f64> = (-span..=span)
        .filter_map(|d| {
            let k = deepest as isize + d;
            if closed_a {
                let m = (n - 1) as isize;
                Some(places_a[k.rem_euclid(m) as usize].t + k.div_euclid(m) as f64 * period)
            } else {
                (0..n as isize).contains(&k).then(|| places_a[k as usize].t)
            }
        })
        .collect();
    let slopes: Vec<f64> = window.iter().map(|s| probe(*s).1).collect();
    let lows = window
        .windows(2)
        .zip(slopes.windows(2))
        .filter(|(_, g)| g[0] < 0.0 && g[1] >= 0.0)
        .map(|(w, _)| low_between(w[0], w[1], |s| probe(s).1));
    let ends = [places_a[0].t, places_a[n - 1].t]
        .into_iter()
        .filter(|e| !closed_a && window.contains(e));
    lows.chain(ends)
        .map(|s| (s, probe(s)))
        .min_by(|x, y| x.1 .0.total_cmp(&y.1 .0))
}

/// The first curve searched over all its places for the low of `probe`'s
/// distance: its ends, and each bracket where the slope turns from
/// falling to rising, closed in on.
fn searched(places_a: &[Place], probe: &Probe) -> (f64, (f64, f64, f64)) {
    let slopes: Vec<f64> = places_a.iter().map(|p| probe(p.t).1).collect();
    places_a
        .windows(2)
        .zip(slopes.windows(2))
        .filter(|(_, g)| g[0] < 0.0 && g[1] >= 0.0)
        .map(|(w, _)| low_between(w[0].t, w[1].t, |s| probe(s).1))
        .chain([places_a[0].t, places_a[places_a.len() - 1].t])
        .map(|s| (s, probe(s)))
        .min_by(|x, y| x.1 .0.total_cmp(&y.1 .0))
        .expect("a curve has ends")
}

/// A curve piece's curve, its places, and `(from, to, closed)`.
type CurvePiece<'a> = (&'a Curve, &'a [Place], (f64, f64, bool));

/// A curve piece's [`CurvePiece`]; `None` for a line, an arc or a circle.
fn curve_of(p: &Piece) -> Option<CurvePiece<'_>> {
    match p {
        Piece::Curve {
            curve,
            from,
            to,
            closed,
            places,
        } => Some((curve, places, (*from, *to, *closed))),
        _ => None,
    }
}

/// A point's nearest feature on an outline.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Feature {
    Piece(usize),
    Corner(usize),
}

/// A point against an outline.
#[derive(Debug, Clone, Copy)]
struct Closest {
    /// The outline's nearest point.
    point: DVec2,
    /// The point's distance from it, negative inside the material.
    distance: f64,
    /// Unit direction moving the point away from the outline: out of the
    /// material from inside.
    push: DVec2,
    feature: Feature,
}

impl Outline {
    /// `p` against the outline: its nearest feature (a piece's interior or
    /// a corner), as [`Outline::inside`] finds it.
    fn closest(&self, p: DVec2) -> Closest {
        self.closest_within(p, f64::INFINITY)
            .expect("a point within reach")
    }

    /// How far from its pieces the outline is searched for a point's
    /// nearest feature: the largest piece's size.
    fn reach(&self) -> f64 {
        self.bounds.iter().map(|b| b.1).fold(0.0, f64::max)
    }

    /// How far `p` is at least from every piece: from the nearest circle
    /// round one, and that circle's centre.
    fn lower_bound(&self, p: DVec2) -> (f64, DVec2) {
        self.bounds
            .iter()
            .map(|(c, r)| ((p.distance(*c) - r).max(0.0), *c))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .expect("an outline has a piece")
    }

    /// [`Outline::closest`], or `None` where every piece lies farther than
    /// `reach` from `p`. The pieces are located nearest circle first, and
    /// only while a circle round one comes nearer than the nearest feature
    /// found.
    fn closest_within(&self, p: DVec2, reach: f64) -> Option<Closest> {
        if self.lower_bound(p).0 > reach {
            return None;
        }
        let mut order: Vec<(f64, usize)> = self
            .bounds
            .iter()
            .enumerate()
            .map(|(k, (c, r))| ((p.distance(*c) - r).max(0.0), k))
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        type Found = Option<(f64, DVec2, DVec2, Feature)>;
        let consider = |best: &mut Found, q: DVec2, outward: DVec2, feature: Feature| {
            let d = p.distance(q);
            if best.is_none_or(|b| d < b.0) {
                *best = Some((d, q, outward, feature));
            }
        };
        let mut best: Found = None;
        for k in 0..self.corners() {
            let (v, back, ahead) = self.corner(k);
            consider(
                &mut best,
                v,
                right(ahead - back).normalize_or_zero(),
                Feature::Corner(k),
            );
        }
        for (lower, k) in order {
            if best.is_some_and(|b| lower > b.0) {
                break;
            }
            if let (Nearest::Inside(q), outward) = self.pieces[k].locate(p) {
                consider(&mut best, q, outward, Feature::Piece(k));
            }
        }
        let (d, point, outward, feature) = best.expect("an outline has a piece");
        let inside = (p - point).dot(outward) < 0.0;
        let away = if d > 0.0 { (p - point) / d } else { outward };
        Some(Closest {
            point,
            distance: if inside { -d } else { d },
            push: if inside { -away } else { away },
            feature,
        })
    }

    /// Whether corner `k` carries a push from the way `d` points out of it:
    /// it is convex and `d` lies between its two pieces' outward normals
    /// (to rounding), or, between two lines, it presses on a line
    /// (`on_line`; see the module notes).
    fn faces(&self, k: usize, d: DVec2, on_line: bool) -> bool {
        let (_, back, ahead) = self.corner(k);
        let (n1, n2) = (right(-back), right(ahead));
        let lines = matches!(self.pieces[k], Piece::Line { .. })
            && matches!(
                self.pieces[(k + self.pieces.len() - 1) % self.pieces.len()],
                Piece::Line { .. }
            );
        (-back).perp_dot(ahead) > 0.0
            && ((on_line && lines) || n1.perp_dot(d) >= -FACING && d.perp_dot(n2) >= -FACING)
    }

    /// Whether `feature` of this outline is a line.
    fn on_line(&self, feature: Feature) -> bool {
        matches!(feature, Feature::Piece(k) if matches!(self.pieces[k], Piece::Line { .. }))
    }

    /// The candidates against `other`, whose frame `map` carries into this
    /// one's (see the module notes): this outline's corners, the other's
    /// corners, then the pairs of pieces, each in order. Each touch is at
    /// this outline's point, its normal pushing this outline.
    pub(crate) fn against_profile(&self, other: &Outline, map: Map2) -> Vec<Touch> {
        let inverse = map.inverse();
        let mut out = Vec::new();
        let touch = |point: DVec2, normal: DVec2, depth: f64, carries: bool| Touch {
            point,
            normal,
            depth,
            share: if carries { 1.0 } else { 0.0 },
        };
        // A corner farther than a piece's size from the other outline
        // reports how far it is at least, and carries nothing.
        let far = |p: DVec2, outline: &Outline| {
            let (lower, centre) = outline.lower_bound(p);
            ((p - centre).normalize_or(DVec2::X), lower)
        };
        for k in 0..self.corners() {
            let v = self.corner(k).0;
            let at = inverse.point(v);
            match other.closest_within(at, other.reach()) {
                Some(c) => {
                    let push = map.vector(c.push);
                    out.push(touch(
                        v,
                        push,
                        -c.distance,
                        self.faces(k, -push, other.on_line(c.feature)),
                    ));
                }
                None => {
                    let (push, lower) = far(at, other);
                    out.push(touch(v, map.vector(push), -lower, false));
                }
            }
        }
        for k in 0..other.corners() {
            let w = map.point(other.corner(k).0);
            match self.closest_within(w, self.reach()) {
                Some(c) => {
                    let carries = other.faces(k, -inverse.vector(c.push), self.on_line(c.feature))
                        && !matches!(c.feature, Feature::Corner(_));
                    out.push(touch(c.point, -c.push, -c.distance, carries));
                }
                None => {
                    let (push, lower) = far(w, self);
                    out.push(touch(w, -push, -lower, false));
                }
            }
        }
        let carried: Vec<Option<Piece>> = other.pieces.iter().map(|p| p.mapped(&map)).collect();
        for (i, a) in self.pieces.iter().enumerate() {
            for (j, b) in other.pieces.iter().enumerate() {
                if !paired(a, b) {
                    continue;
                }
                // A curve's pair farther apart than a piece's size carries
                // nothing: its search is skipped.
                let ((ca, ra), (cb, rb)) = (self.bounds[i], other.bounds[j]);
                let cb = map.point(cb);
                let gap = ca.distance(cb) - ra - rb;
                if (curve_of(a).is_some() || curve_of(b).is_some()) && gap > ra.max(rb) {
                    out.push(touch(ca, (ca - cb).normalize_or(DVec2::X), -gap, false));
                    continue;
                }
                let meet = match (curve_of(a), curve_of(b)) {
                    (Some(ca), Some(cb)) => curves(ca, cb, &map),
                    (Some((curve, places, ends)), None) => curve_and(
                        curve,
                        places,
                        ends,
                        carried[j].as_ref().expect("a closed form"),
                    ),
                    (None, Some((curve, places, ends))) => {
                        let mine = a.mapped(&inverse).expect("a closed form");
                        curve_and(curve, places, ends, &mine).swapped(&map)
                    }
                    (None, None) => closed_forms(a, carried[j].as_ref().expect("a closed form")),
                };
                // An overlap is each point inside the other outline, the
                // nearest feature there the other piece.
                let buried =
                    |c: Closest, k: usize| c.distance < 0.0 && c.feature == Feature::Piece(k);
                let carries = meet.within
                    && (meet.depth <= 0.0
                        || buried(other.closest(inverse.point(meet.on_a)), j)
                            && buried(self.closest(meet.on_b), i));
                let depth = if carries {
                    meet.depth
                } else {
                    meet.depth.min(0.0)
                };
                out.push(touch(meet.on_a, meet.normal, depth, carries));
            }
        }
        out
    }

    /// How many corner candidates lead [`Outline::against_profile`]'s list
    /// against `other`.
    pub(crate) fn corner_candidates(&self, other: &Outline) -> usize {
        self.corners() + other.corners()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cam::ProfileSegment;

    fn close(a: f64, b: f64, tol: f64, what: &str) {
        assert!((a - b).abs() <= tol, "{what}: {a} vs {b}");
    }

    /// A map and its inverse undo each other, turning or reflecting.
    #[test]
    fn maps_invert() {
        let turn = Map2::new(
            DVec2::new(0.6, 0.8),
            DVec2::new(-0.8, 0.6),
            DVec2::new(1.0, -2.0),
        );
        let flip = Map2::new(
            DVec2::new(0.6, 0.8),
            DVec2::new(0.8, -0.6),
            DVec2::new(-0.5, 0.25),
        );
        for map in [turn, flip] {
            let p = DVec2::new(0.3, -1.7);
            let back = map.inverse().point(map.point(p));
            assert!(back.distance(p) < 1e-15, "{back:?}");
        }
        assert!(!turn.mirrors() && flip.mirrors());
    }

    /// A unit square on a disc's top, a corner down: the corner carries at
    /// its depth in the disc; a disc on the square's top face meets it
    /// along the common normal.
    #[test]
    fn corners_and_pairs_find_the_overlap() {
        let square = Outline::new(&[
            ProfileSegment::line(DVec2::new(0.0, -1.0), DVec2::new(1.0, 0.0)),
            ProfileSegment::line(DVec2::new(1.0, 0.0), DVec2::new(0.0, 1.0)),
            ProfileSegment::line(DVec2::new(0.0, 1.0), DVec2::new(-1.0, 0.0)),
            ProfileSegment::line(DVec2::new(-1.0, 0.0), DVec2::new(0.0, -1.0)),
        ])
        .unwrap();
        let disc = Outline::new(&[ProfileSegment::circle(DVec2::ZERO, 1.0)]).unwrap();
        // The disc's centre 1.9 below the square's: the bottom corner sits
        // 0.1 deep.
        let below = Map2::new(DVec2::X, DVec2::Y, DVec2::new(0.0, -1.9));
        let touches = square.against_profile(&disc, below);
        let carrying: Vec<&Touch> = touches.iter().filter(|t| t.share > 0.0).collect();
        assert_eq!(carrying.len(), 1, "{touches:?}");
        close(carrying[0].depth, 0.1, 1e-15, "corner depth");
        assert!(carrying[0].normal.distance(DVec2::Y) < 1e-15);
        // Seen from the disc, the square's corner is the other outline's.
        let above = below.inverse();
        let touches = disc.against_profile(&square, above);
        let carrying: Vec<&Touch> = touches.iter().filter(|t| t.share > 0.0).collect();
        assert_eq!(carrying.len(), 1, "{touches:?}");
        close(carrying[0].depth, 0.1, 1e-15, "corner depth from the disc");
        assert!(carrying[0].normal.distance(-DVec2::Y) < 1e-15);
        // A disc of radius 1 whose centre is 1.5 from the square's centre
        // along its face normal: 1 + √½ − 1.5 deep on the face.
        let n = DVec2::new(1.0, 1.0).normalize();
        let on_face = Map2::new(DVec2::X, DVec2::Y, 1.5 * n);
        let touches = square.against_profile(&disc, on_face);
        let carrying: Vec<&Touch> = touches.iter().filter(|t| t.share > 0.0).collect();
        assert_eq!(carrying.len(), 1, "{touches:?}");
        close(carrying[0].depth, 0.5_f64.sqrt() - 0.5, 1e-15, "face depth");
        assert!(carrying[0].normal.distance(-n) < 1e-15);
    }
}
