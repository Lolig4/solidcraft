//! A convex round wider than a cylinder beside its edge (not upstream; solidcore's): the case of
//! [`plan_past_narrow_side`](super::plan_past_narrow_side) where the narrow face is no flat one.
//!
//! The upright edge between a flat wall and the outside of a boss's cylinder, where another wall
//! stands on the cylinder a little further round: the cylinder between the edge and that foot is
//! narrower than the round. The section square to the edge is the same all along, as between flat
//! faces, only that the narrow side is an arc in it. So the same two rounds answer it: the ball
//! through the foot tangent to the flat face, or the ball tangent to both faces trimmed at the
//! floor (the wall beyond the foot).
//!
//! The edge may end at a flat wall square to it (a pocket's ceiling), which the round stops at.

use super::{
    bound_run_ends, kept_holds, one, round_past_side, NarrowSide, RunOut, RunOutKind,
    ONE_PRISM_ANGLE,
};
use crate::blend::fill_past_rim::{exact_ruling, Ruling};
use crate::blend::straight_wedge::{ruled_wedge, straight_along, StraightWedge};
use crate::topology::topology_traverser::face_edges;
use crate::topology::{edge, vertex, EdgeId, FaceId};
use crate::{Brep, Kernel, Point3, Result, Vec3};

/// The samples a curve is recognised as a circle by, as the fillet solver takes.
const ARC_SAMPLES: u64 = 11;

/// The cylinder a narrow face lies on, convex, its axis along the round's edge.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RoundSide {
    /// A point of the axis.
    pub(super) axis: Point3,
    /// The cylinder's radius.
    pub(super) radius: f64,
    /// A point of the far edge, square across from the round's edge.
    pub(super) foot: Point3,
    /// The cylinder's outward normal there.
    pub(super) foot_out: Vec3,
}

type P2 = [f64; 2];

fn sub(p: P2, q: P2) -> P2 {
    [p[0] - q[0], p[1] - q[1]]
}

fn dot(p: P2, q: P2) -> f64 {
    p[0] * q[0] + p[1] * q[1]
}

fn cross(p: P2, q: P2) -> f64 {
    p[0] * q[1] - p[1] * q[0]
}

/// Whether `q` lies on the circle about `axis` strictly between the edge (the section's origin) and
/// `foot`, the shorter way round.
fn between(axis: P2, foot: P2, q: P2) -> bool {
    let (e, f, q) = (sub([0.0; 2], axis), sub(foot, axis), sub(q, axis));
    let way = cross(e, f).signum();
    cross(e, q) * way > 0.0 && cross(q, f) * way > 0.0
}

impl RoundSide {
    /// Whether the ball of radius `r` about `c`, through the foot, holds the cylinder's whole arc
    /// between the edge and the foot outside it, so that the round takes all of it: the edge lies
    /// outside the ball, and the two circles' other crossing (the foot mirrored in the line of
    /// their centres) is not on the arc.
    pub(super) fn clears(&self, axis: P2, foot: P2, c: P2, r: f64, tolerance: f64) -> bool {
        let line = sub(c, axis);
        let square = dot(line, line);
        if square <= tolerance * tolerance || dot(c, c) <= (r + tolerance) * (r + tolerance) {
            return false;
        }
        let from = sub(foot, axis);
        let along = 2.0 * dot(from, line) / square;
        let other = [0, 1].map(|i| axis[i] + line[i] * along - from[i]);
        let apart = sub(other, foot);
        // (the ball touching the cylinder at the foot is the round as wide as the cylinder)
        dot(apart, apart) <= tolerance * tolerance || !between(axis, foot, other)
    }

    /// The centre of the ball of radius `r` inside the cylinder tangent to it and to the kept face
    /// (into it along `a_in`, its outward normal `a_out`), and how far in from the edge it touches
    /// that face; `None` where there is none, or where it touches the cylinder before the foot.
    pub(super) fn tangent_ball(
        &self,
        axis: P2,
        foot: P2,
        [a_in, a_out]: [P2; 2],
        r: f64,
        tolerance: f64,
    ) -> Option<(P2, f64)> {
        let within = self.radius - r;
        if within.is_nan() || within <= tolerance {
            return None;
        }
        // |a_in s - a_out r - axis| = within, the nearer to the edge
        let from = [0, 1].map(|i| -a_out[i] * r - axis[i]);
        let half = dot(from, a_in);
        let under = half * half - dot(from, from) + within * within;
        if under.is_nan() || under <= 0.0 {
            return None;
        }
        let roots = [-half - under.sqrt(), -half + under.sqrt()];
        let s = roots.into_iter().find(|s| *s > tolerance)?;
        let c = [0, 1].map(|i| a_in[i] * s - a_out[i] * r);
        let touch = [0, 1].map(|i| axis[i] + (c[i] - axis[i]) * (self.radius / within));
        // past the foot: the foot between the edge and the contact
        between(axis, touch, foot).then_some((c, s))
    }
}

/// A point `h` out past where the cylinder's tangents at the edge (outward normal `outs[0]`) and at
/// `foot` (`outs[1]`) meet; `None` where they do not, or where it lies behind the floor whose
/// outward normal is `floor`.
pub(super) fn over(outs: [P2; 2], foot: P2, floor: P2, h: f64) -> Option<P2> {
    let [e, f] = outs;
    let det = cross(e, f);
    if det.is_nan() || det.abs() <= ONE_PRISM_ANGLE {
        return None;
    }
    // e . p = 0 and f . p = f . foot
    let c = dot(f, foot);
    let meet = [-c * e[1] / det, c * e[0] / det];
    let out = [e[0] + f[0], e[1] + f[1]];
    let length = dot(out, out).sqrt();
    if length.is_nan() || length <= ONE_PRISM_ANGLE {
        return None;
    }
    let p = [0, 1].map(|i| meet[i] + out[i] / length * h);
    (dot(sub(p, foot), floor) > 0.0).then_some(p)
}

/// The run-out of the round `r` of `e`, a convex straight edge between a flat face and a convex
/// cylinder about an axis along it that is narrower than the round, its far side one concave edge
/// to a flat face ([`super::plan_past_narrow_side`]), and the edge's wedge. `None` where that is not
/// the case, where anything but the cylinder's own ends bounds it within the edge's length, or where
/// the round finds no contact on the flat face.
///
/// # Errors
/// The kernel's errors from the wedges and the topology walks.
pub(super) fn plan(
    k: &Kernel,
    b: &mut Brep,
    e: EdgeId,
    r: f64,
    keep_edges: bool,
    size: f64,
    tolerance: f64,
) -> Result<Option<(StraightWedge, RunOut)>> {
    let Some(w) = ruled_wedge(k, b, e, tolerance)? else {
        return Ok(None);
    };
    if w.concave {
        return Ok(None);
    }
    let [f0, f1] = w.faces;
    let (n, axis, radius) = match (exact_ruling(k, b, f0)?, exact_ruling(k, b, f1)?) {
        (Some(Ruling::Axis { origin, radius, .. }), Some(Ruling::Plane { .. })) => {
            (0, origin, radius)
        }
        (Some(Ruling::Plane { .. }), Some(Ruling::Axis { origin, radius, .. })) => {
            (1, origin, radius)
        }
        _ => return Ok(None),
    };
    let (narrow, kept_face, out) = if n == 0 {
        (f0, f1, w.normals[0])
    } else {
        (f1, f0, w.normals[1])
    };
    // the outside of the cylinder: its normal away from the axis
    if (w.start - axis).dot(out) <= 0.0 {
        return Ok(None);
    }
    let Some(far) = far_edge(k, b, &w, narrow, tolerance)? else {
        return Ok(None);
    };
    if !far.concave {
        return Ok(None);
    }
    let floor_out = match far.faces {
        [f, _] if f == narrow => far.normals[1],
        [_, f] if f == narrow => far.normals[0],
        _ => return Ok(None),
    };
    let across = |v: Vec3| v - w.along * v.dot(w.along);
    let foot = w.start + across(far.start - w.start);
    let Ok(foot_out) = across(foot - axis).unitize() else {
        return Ok(None);
    };
    let ns = NarrowSide {
        n,
        width: (foot - w.start).length(),
        floor_out,
        kept_face,
        round: Some(RoundSide {
            axis,
            radius,
            foot,
            foot_out,
        }),
    };
    let Some(plain) = one(&w, RunOutKind::Round, r, size, tolerance) else {
        return Ok(None);
    };
    let Some((mut p, contact)) = round_past_side(&w, &plain, r, keep_edges, &ns, tolerance) else {
        return Ok(None);
    };
    if !kept_holds(k, b, &w, &ns, contact, tolerance)? {
        return Ok(None);
    }
    Ok(bound_run_ends(k, b, &w, &mut p, contact)?.then_some((w, p)))
}

/// The far edge of the cylinder `f` beside `w`'s edge: the one straight edge of it off the edge's
/// line, along the edge over its whole length, and its wedge. Every other edge of the face runs on
/// the edge's line or lies past the edge's ends, so nothing else meets the strip between the two.
fn far_edge(
    k: &Kernel,
    b: &mut Brep,
    w: &StraightWedge,
    f: FaceId,
    tolerance: f64,
) -> Result<Option<StraightWedge>> {
    let length = (w.end - w.start).length();
    let mut far = None;
    for o in face_edges(b, f)? {
        if o == w.edge {
            continue;
        }
        let (Some(s), Some(t)) = (edge::start_vertex(b, o)?, edge::end_vertex(b, o)?) else {
            return Ok(None);
        };
        let ends = [vertex::point(b, s)?, vertex::point(b, t)?].map(|p| (p - w.start).dot(w.along));
        let past =
            ends.iter().all(|a| *a <= tolerance) || ends.iter().all(|a| *a >= length - tolerance);
        if past {
            // a straight edge lies past the end with its ends, a circle about the axis with them
            let Some(curve) = edge::curve(b, o)? else {
                return Ok(None);
            };
            let from = vertex::point(b, s)?;
            let straight = match (vertex::point(b, t)? - from).unitize() {
                Ok(along) => straight_along(curve, from, along, tolerance)?,
                Err(_) => false,
            };
            let about = !straight
                && curve.is_arc(k, ARC_SAMPLES, tolerance)?.is_some_and(|arc| {
                    let axis = arc.0.z_axis();
                    axis.cross(w.along).length() <= ONE_PRISM_ANGLE * axis.length()
                });
            if straight || about {
                continue;
            }
            return Ok(None);
        }
        let Some(ow) = ruled_wedge(k, b, o, tolerance)? else {
            return Ok(None);
        };
        if ow.along.cross(w.along).length() > ONE_PRISM_ANGLE.max(tolerance / length) {
            return Ok(None);
        }
        let off = ow.start - w.start;
        if (off - w.along * off.dot(w.along)).length() <= tolerance {
            // another piece of the edge's own line
            continue;
        }
        let spans = ends[0].min(ends[1]) <= tolerance && ends[0].max(ends[1]) >= length - tolerance;
        if !spans || far.replace(ow).is_some() {
            return Ok(None);
        }
    }
    Ok(far)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A cylinder of radius 5 about the origin, the edge at 3-4-5, the flat face `x = 4`.
    fn side(foot: P2) -> (RoundSide, P2, P2) {
        let at = |p: P2| [p[0] - 4.0, p[1] - 3.0];
        let side = RoundSide {
            axis: Point3::new(0.0, 0.0, 0.0),
            radius: 5.0,
            foot: Point3::new(foot[0], foot[1], 0.0),
            foot_out: Vec3::new(foot[0] / 5.0, foot[1] / 5.0, 0.0),
        };
        (side, at([0.0; 2]), at(foot))
    }

    #[test]
    fn a_ball_inside_a_cylinder_touches_it_past_a_near_foot_only() {
        let (s, axis, foot) = side([3.0, 4.0]);
        let faces = [[0.0, -1.0], [1.0, 0.0]];
        // r 3 inside r 5: its centre 2 from the axis, at x = 1
        let (c, t) = s.tangent_ball(axis, foot, faces, 3.0, 1e-9).unwrap();
        assert!((c[0] + 4.0 - 1.0).abs() < 1e-12 && (c[1] + 3.0 - 3.0_f64.sqrt()).abs() < 1e-12);
        assert!((t - (3.0 - 3.0_f64.sqrt())).abs() < 1e-12);
        // it touches at (2.5, 4.33), before a foot at x = 1.4
        let (s, axis, foot) = side([1.4, 4.8]);
        assert!(s.tangent_ball(axis, foot, faces, 3.0, 1e-9).is_none());
        // no ball as wide as the cylinder is tangent to it inside
        let (s, axis, foot) = side([3.0, 4.0]);
        assert!(s.tangent_ball(axis, foot, faces, 5.0, 1e-9).is_none());
    }

    #[test]
    fn the_ball_through_the_foot_takes_the_whole_arc_or_is_none() {
        let through = |x: f64, y: f64, r: f64| {
            let (s, axis, foot) = side([x, y]);
            let c = [-r, y - 3.0 - (r * r - (x - 4.0 + r).powi(2)).sqrt()];
            s.clears(axis, foot, c, r, 1e-9)
        };
        assert!(through(3.0, 4.0, 3.0));
        // the round of 3 fits the arc up to x = 1.4: the ball through that foot would cut into it
        assert!(!through(1.4, 4.8, 3.0));
    }
}
