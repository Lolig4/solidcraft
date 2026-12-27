//! A concave round wider than the wall its edge ends at, where that wall turns away into others
//! (not upstream; solidcore's).
//!
//! The corner between a floor and a wall runs into the side of a post that is narrower than the
//! round, and another wall stands a little further back beside the post. The round's contact line
//! on the floor passes the post's corner, so no single face ends the round and the executives
//! refuse it. The round itself is plain there: the ball rolls on along the edge's line, its contact
//! on the floor going on past the post's corner up to the next wall, and everything it sweeps
//! that is not air already is the walls' own material. So the fill is the air within the
//! round's section carried on along the edge's line, closed by the walls it meets.
//!
//! The walls are read off the floor's outline: from the edge's end, concave edge by concave
//! edge, out to where the contact line leaves the floor. The fill has a face on each of them, one
//! on each face of the edge, the round, and one on each plane it stops at where the edge ends
//! in the open. [`RunOut::fill_faces`] holds the build to exactly those: a hole or a dent in a
//! wall, a boss in the corner, or a wall too low to close the round gives the fill another face,
//! and the round stays refused.
//!
//! The contact line may pass the last corner by a hair. Between the floor and the round, which is
//! tangent to it, the air there is thinner than the part's tolerance long before the hair is as
//! short: such a strip is no face of the fill, the round just meets the floor over it
//! ([`strip_is_face`]).

use super::{
    clear_of_each_other, ends_square, holds_contact_line, one, vertex, RunOut, RunOutKind,
    StraightWedge,
};
use crate::blend::fillet_solver::p5::is_concave_edge;
use crate::blend::straight_wedge::flat_wedge;
use crate::geom::tol::{brep_zone_tol_3d, SmallTopoType};
use crate::query::brep::{calculate_bounding_box, BoundingBoxOptions};
use crate::topology::topology_traverser::face_edges;
use crate::topology::{edge, EdgeId, FaceId, VertexId};
use crate::{Brep, Kernel, Result, Vec3};

/// The run-outs of concave rounds `edges` (radii `each`), at least one end of each running into a
/// wall narrower than the round that turns into another. `None` where that is not the case: every
/// edge straight between flat faces ([`flat_wedge`]), each of its faces holding the contact line
/// between its ends, and each end either in the open, on flat faces square to the edge, or between
/// walls out to the contact lines on both faces ([`walls_to_contact`]).
///
/// # Errors
/// The kernel's errors from the wedges, the topology walks and the bounding box.
pub fn plan_into_walls(
    k: &Kernel,
    b: &mut Brep,
    edges: &[EdgeId],
    each: &[f64],
) -> Result<Option<Vec<RunOut>>> {
    if edges.len() != each.len() || edges.is_empty() {
        return Ok(None);
    }
    let size = calculate_bounding_box(k, &mut *b, BoundingBoxOptions::default())?
        .size()
        .length();
    if !(size > 0.0 && size.is_finite()) {
        return Ok(None);
    }
    let tolerance = (size * 1e-9).max(1e-9);
    let mut wedges = Vec::new();
    let mut plans = Vec::new();
    for (&e, &r) in edges.iter().zip(each) {
        let Some(w) = flat_wedge(k, b, e, tolerance)?.filter(|w| w.concave) else {
            return Ok(None);
        };
        let Some(mut p) = one(&w, RunOutKind::Round, r, size, tolerance) else {
            return Ok(None);
        };
        if !into_walls(k, b, &w, r, &mut p)? {
            return Ok(None);
        }
        wedges.push(w);
        plans.push(p);
    }
    Ok(clear_of_each_other(&wedges, &plans, each, tolerance).then_some(plans))
}

/// Whether `w`'s round `p` is one [`plan_into_walls`] takes; `p` then stops at the ends in the open
/// and knows its fill's faces.
fn into_walls(k: &Kernel, b: &mut Brep, w: &StraightWedge, r: f64, p: &mut RunOut) -> Result<bool> {
    let tolerance = p.tolerance;
    let length = (w.end - w.start).length();
    // the round's own face and the two it rolls on
    let mut faces = 3;
    let zone = brep_zone_tol_3d(k, b, SmallTopoType::default()).max(tolerance);
    let mut turns = false;
    let mut open = false;
    for (i, v) in w.vertices.into_iter().enumerate() {
        // (a concave edge that leaves the round's side, as of a wall that ends flush there, is no
        // wall it runs into)
        let mut walled = false;
        for (&face, &into) in w.faces.iter().zip(&w.into) {
            for other in face_edges(b, face)? {
                let Some(far) = far_end(b, other, v)?.filter(|_| other != w.edge) else {
                    continue;
                };
                let inward = (vertex::point(b, far)? - w.start).dot(into) > tolerance;
                walled = walled || (inward && is_concave_edge(k, b, other)?);
            }
        }
        if walled {
            let mut walls: Vec<FaceId> = Vec::new();
            for (&face, &into) in w.faces.iter().zip(&w.into) {
                let Some(met) = walls_to_contact(k, b, w, face, into, v, p.reach, tolerance)?
                else {
                    return Ok(false);
                };
                turns = turns || met.len() > 1;
                for (wall, depth) in met {
                    match strip_is_face(r, p.reach - depth, zone) {
                        Some(true) if !walls.contains(&wall) => walls.push(wall),
                        Some(_) => {}
                        None => return Ok(false),
                    }
                }
            }
            faces += walls.len();
        } else {
            open = true;
            faces += 1;
            if i == 0 {
                p.from = 0.0;
            } else {
                p.to = length;
            }
        }
    }
    if !turns {
        return Ok(false);
    }
    if open && !open_ends_square(k, b, w, p, [tolerance, zone])? {
        return Ok(false);
    }
    // (the line's own ends lie on the faces' outlines)
    let within = [4.0 * tolerance, length - 4.0 * tolerance];
    if within[0] >= within[1] {
        return Ok(false);
    }
    for (&face, &into) in w.faces.iter().zip(&w.into) {
        if !holds_contact_line(k, b, w, face, into, within, p.reach, tolerance)? {
            return Ok(false);
        }
    }
    p.fill_faces = Some(faces);
    Ok(true)
}

/// [`ends_square`] of the ends `p` stops at alone.
fn open_ends_square(
    k: &Kernel,
    b: &mut Brep,
    w: &StraightWedge,
    p: &RunOut,
    within: [f64; 2],
) -> Result<bool> {
    let length = (w.end - w.start).length();
    let mut ends = *w;
    let [start, end] = w.vertices;
    // (an end between walls is read as the other, open one)
    if p.from != 0.0 {
        ends.start = w.end;
        ends.vertices = [end, end];
    } else if p.to != length {
        ends.end = w.start;
        ends.vertices = [start, start];
    }
    Ok(ends_square(k, b, &ends, p.reach, within)?.is_some())
}

/// Whether the air between a floor and the ball of radius `r` on it is a face's height, `short` of
/// where the ball touches the floor: `false` where it is within `zone`, the tolerance the part's
/// faces are joined to, and `None` where it is over that by too little to tell.
fn strip_is_face(r: f64, short: f64, zone: f64) -> Option<bool> {
    let height = r - (r * r - short * short).max(0.0).sqrt();
    if height <= zone {
        Some(false)
    } else if height > 10.0 * zone {
        Some(true)
    } else {
        None
    }
}

/// The end of `e` other than `v`; `None` where `v` is no end of it, or both.
fn far_end(b: &mut Brep, e: EdgeId, v: VertexId) -> Result<Option<VertexId>> {
    Ok(match (edge::start_vertex(b, e)?, edge::end_vertex(b, e)?) {
        (Some(s), Some(t)) if s == v && t != v => Some(t),
        (Some(s), Some(t)) if t == v && s != v => Some(s),
        _ => None,
    })
}

/// The walls the outline of `face` (one of `w`'s, into it along `into`) runs along from `w`'s end
/// `v` out to `reach` in from the edge, each across a concave edge of the face, never
/// back towards the edge, with how far in from the edge each is met first. `None` where the outline is not so, or comes to `reach` within the tolerance.
#[allow(clippy::too_many_arguments)]
fn walls_to_contact(
    k: &Kernel,
    b: &mut Brep,
    w: &StraightWedge,
    face: FaceId,
    into: Vec3,
    v: VertexId,
    reach: f64,
    tolerance: f64,
) -> Result<Option<Vec<(FaceId, f64)>>> {
    let outline = face_edges(b, face)?;
    let mut walls: Vec<(FaceId, f64)> = Vec::new();
    let (mut last, mut at, mut depth) = (w.edge, v, 0.0);
    // every edge of the outline once at most
    for _ in &outline {
        let mut next = None;
        for &o in &outline {
            if o == last {
                continue;
            }
            let Some(far) = far_end(b, o, at)? else {
                continue;
            };
            if next.replace((o, far)).is_some() {
                return Ok(None);
            }
        }
        let Some((o, far)) = next else {
            return Ok(None);
        };
        if !is_concave_edge(k, b, o)? {
            return Ok(None);
        }
        let others = edge::faces(b, o, None)?;
        let [wall] = others
            .iter()
            .filter(|f| **f != face)
            .copied()
            .collect::<Vec<_>>()[..]
        else {
            return Ok(None);
        };
        if !walls.iter().any(|(met, _)| *met == wall) {
            walls.push((wall, depth));
        }
        let in_from_edge = (vertex::point(b, far)? - w.start).dot(into);
        if in_from_edge >= reach + tolerance {
            return Ok(Some(walls));
        }
        if in_from_edge < depth - tolerance || in_from_edge >= reach - tolerance {
            return Ok(None);
        }
        (last, at, depth) = (o, far, in_from_edge);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_strip_as_thin_as_the_tolerance_is_no_face() {
        // a hair of 0.004 short of the contact is 2e-6 high under a ball of 4
        assert_eq!(strip_is_face(4.0, 0.004, 1e-5), Some(false));
        assert_eq!(strip_is_face(4.0, 0.03, 1e-5), Some(true));
        assert_eq!(strip_is_face(4.0, 4.0, 1e-5), Some(true));
        assert_eq!(strip_is_face(4.0, 0.01, 1e-5), None);
    }
}
