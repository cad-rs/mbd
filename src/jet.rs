//! Second-order jets: a value with its first and second derivative along one
//! motion (forward-mode differentiation).
//!
//! The constraint residuals are written once, over jets. Evaluated with a
//! body motion `(v, ω)` and zero accelerations, a residual jet carries
//! - `v`: the residual itself (the position level),
//! - `d`: the residual rate `Φ_q · q̇` (the velocity level; with a unit motion
//!   in one tangent coordinate this is one Jacobian column, exact),
//! - `dd`: the velocity-quadratic term `(Φ_q q̇)_q q̇` (the acceleration
//!   level's right side `γ`).
//!
//! so the three kinematic levels cannot disagree about the equations.

use glam::{DQuat, DVec3};

/// A scalar jet.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct Jet {
    pub v: f64,
    pub d: f64,
    pub dd: f64,
}

/// A 3-vector jet.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(crate) struct Jet3 {
    pub v: DVec3,
    pub d: DVec3,
    pub dd: DVec3,
}

impl Jet {
    /// `atan2(s, c)` with its derivatives (the angle of the vector `(c, s)`).
    pub fn atan2(s: Jet, c: Jet) -> Jet {
        let n = s.v * s.v + c.v * c.v;
        if n == 0.0 {
            return Jet::default();
        }
        let num = c.v * s.d - s.v * c.d;
        let dnum = c.v * s.dd - s.v * c.dd;
        let dn = 2.0 * (s.v * s.d + c.v * c.d);
        Jet {
            v: s.v.atan2(c.v),
            d: num / n,
            dd: (dnum * n - num * dn) / (n * n),
        }
    }
}

impl Jet3 {
    pub fn dot(self, o: Jet3) -> Jet {
        Jet {
            v: self.v.dot(o.v),
            d: self.d.dot(o.v) + self.v.dot(o.d),
            dd: self.dd.dot(o.v) + 2.0 * self.d.dot(o.d) + self.v.dot(o.dd),
        }
    }

    pub fn x(self) -> Jet {
        Jet {
            v: self.v.x,
            d: self.d.x,
            dd: self.dd.x,
        }
    }

    pub fn y(self) -> Jet {
        Jet {
            v: self.v.y,
            d: self.d.y,
            dd: self.dd.y,
        }
    }

    pub fn z(self) -> Jet {
        Jet {
            v: self.v.z,
            d: self.d.z,
            dd: self.dd.z,
        }
    }
}

impl std::ops::Sub for Jet3 {
    type Output = Jet3;
    fn sub(self, o: Jet3) -> Jet3 {
        Jet3 {
            v: self.v - o.v,
            d: self.d - o.d,
            dd: self.dd - o.dd,
        }
    }
}

/// A rigid body moving with constant world-frame linear velocity `v` (of
/// its frame origin) and angular velocity `w`, at pose `(t, r)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct BodyMotion {
    pub t: DVec3,
    pub r: DQuat,
    pub v: DVec3,
    pub w: DVec3,
}

/// What a joint's rows are written over ([`crate::joint::joint_rows`]): a
/// jet along one motion, or lanes of first derivatives along several.
pub(crate) trait RowVector: Copy + std::ops::Sub<Output = Self> {
    type Scalar: Copy;
    fn dot(self, o: Self) -> Self::Scalar;
    fn x(self) -> Self::Scalar;
    fn y(self) -> Self::Scalar;
    fn z(self) -> Self::Scalar;
}

impl RowVector for Jet3 {
    type Scalar = Jet;
    fn dot(self, o: Self) -> Jet {
        Jet3::dot(self, o)
    }
    fn x(self) -> Jet {
        Jet3::x(self)
    }
    fn y(self) -> Jet {
        Jet3::y(self)
    }
    fn z(self) -> Jet {
        Jet3::z(self)
    }
}

/// First-derivative lanes carried at once: one per unit motion of the two
/// bodies a joint links (six each).
pub(crate) const LANES: usize = 12;

/// A scalar with its first derivatives along [`LANES`] motions at once.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Lanes {
    pub v: f64,
    pub d: [f64; LANES],
}

/// A 3-vector with its first derivatives along [`LANES`] motions at once:
/// a joint's Jacobian columns in one pass, each lane the arithmetic of a
/// [`Jet3`]'s first derivative, so each column is the same to the bit.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Lanes3 {
    pub v: DVec3,
    pub d: [DVec3; LANES],
}

impl std::ops::Sub for Lanes3 {
    type Output = Lanes3;
    fn sub(self, o: Lanes3) -> Lanes3 {
        Lanes3 {
            v: self.v - o.v,
            d: std::array::from_fn(|k| self.d[k] - o.d[k]),
        }
    }
}

impl RowVector for Lanes3 {
    type Scalar = Lanes;
    fn dot(self, o: Self) -> Lanes {
        Lanes {
            v: self.v.dot(o.v),
            d: std::array::from_fn(|k| self.d[k].dot(o.v) + self.v.dot(o.d[k])),
        }
    }
    fn x(self) -> Lanes {
        Lanes {
            v: self.v.x,
            d: std::array::from_fn(|k| self.d[k].x),
        }
    }
    fn y(self) -> Lanes {
        Lanes {
            v: self.v.y,
            d: std::array::from_fn(|k| self.d[k].y),
        }
    }
    fn z(self) -> Lanes {
        Lanes {
            v: self.v.z,
            d: std::array::from_fn(|k| self.d[k].z),
        }
    }
}

/// A marker frame in world space, as jets (or lanes of them): origin and
/// the three axes.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FrameJet<T = Jet3> {
    pub p: T,
    pub x: T,
    pub y: T,
    pub z: T,
}

impl BodyMotion {
    /// The world frame of a marker at `(translation, rotation)` relative to
    /// the body frame.
    pub fn frame(&self, translation: DVec3, rotation: DQuat) -> FrameJet {
        PlacedFrame::new(self.t, self.r, translation, rotation).moving(self.v, self.w)
    }
}

/// A marker frame placed on a body at a pose, before any motion: the body
/// origin, the arm from it to the marker origin and the marker's axes, all
/// world. Placing once and moving along several motions differentiates in
/// several directions without reading and rotating the pose again.
#[derive(Debug, Clone, Copy)]
pub(crate) struct PlacedFrame {
    t: DVec3,
    arm: DVec3,
    axes: [DVec3; 3],
}

impl PlacedFrame {
    /// A marker at `(translation, rotation)` on a body at pose `(t, r)`.
    pub fn new(t: DVec3, r: DQuat, translation: DVec3, rotation: DQuat) -> Self {
        Self {
            t,
            arm: r * translation,
            axes: [
                r * (rotation * DVec3::X),
                r * (rotation * DVec3::Y),
                r * (rotation * DVec3::Z),
            ],
        }
    }

    /// The frame's jets with the body moving at `(v, w)` (no acceleration):
    /// the origin `p = t + arm`, `ṗ = v + ω×arm`, `p̈ = ω×(ω×arm)`, and each
    /// axis `a`, `ȧ = ω×a`, `ä = ω×(ω×a)`.
    pub fn moving(&self, v: DVec3, w: DVec3) -> FrameJet {
        let direction = |a: DVec3| {
            let wa = w.cross(a);
            Jet3 {
                v: a,
                d: wa,
                dd: w.cross(wa),
            }
        };
        let wa = w.cross(self.arm);
        FrameJet {
            p: Jet3 {
                v: self.t + self.arm,
                d: v + wa,
                dd: w.cross(wa),
            },
            x: direction(self.axes[0]),
            y: direction(self.axes[1]),
            z: direction(self.axes[2]),
        }
    }

    /// The frame with its first derivatives along each unit motion of its
    /// body (`[vx, vy, vz, ωx, ωy, ωz]`) in lanes `first..first + 6`, and
    /// still in the others (none: still in all): each lane the first
    /// derivatives [`PlacedFrame::moving`] gives along that motion.
    pub fn lanes(&self, first: Option<usize>) -> FrameJet<Lanes3> {
        let still = |v: DVec3| Lanes3 {
            v,
            d: [DVec3::ZERO; LANES],
        };
        let mut f = FrameJet {
            p: still(self.t + self.arm),
            x: still(self.axes[0]),
            y: still(self.axes[1]),
            z: still(self.axes[2]),
        };
        if let Some(first) = first {
            for dir in 0..6 {
                let (mut v, mut w) = (DVec3::ZERO, DVec3::ZERO);
                if dir < 3 {
                    v[dir] = 1.0;
                } else {
                    w[dir - 3] = 1.0;
                }
                let lane = first + dir;
                f.p.d[lane] = v + w.cross(self.arm);
                f.x.d[lane] = w.cross(self.axes[0]);
                f.y.d[lane] = w.cross(self.axes[1]);
                f.z.d[lane] = w.cross(self.axes[2]);
            }
        }
        f
    }
}
