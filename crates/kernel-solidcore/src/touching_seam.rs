//! Booleans of a body that touches itself where a cylinder closes on itself.
//!
//! A hole whose circle touches the outline of the profile it was extruded with leaves a body that
//! touches itself along a line: the hole's wall is tangent to the flat side there, and no
//! material is between them. Nothing in the body says so. The flat side runs on over the line, and
//! where the profile's circle starts at the contact, the line is the cylinder's own seam. The
//! kernel glues the copies of such a line before a boolean, but not a seam, which has one face on
//! both sides. A tool with a face through the line is then related to one of the two walls only,
//! and the boolean is refused.
//!
//! Such a boolean is run once more with the cylinder split in two halves at the seam and the flat
//! side split along the line, which the kernel glues; the splits are taken out of the result. A
//! cylinder that still goes all the way round after it stays in its two halves.

use std::collections::{BTreeMap, BTreeSet};

use cad_geom::surf::Surf;
use solidcore_record::brep::Brep;
use solidcore_record::{Plane, Vec3};
use solidcraft_geom::Vec3Geom as _;

use crate::body::Body;
use crate::boolean_record::through;
use crate::history::FaceOrigin;
use crate::offset::surf_of;
use crate::{Result, SplitTool, guard};

/// The boolean `run` makes of `a` and `b` with the seams split that either touches itself along,
/// its history over `[a, b]`. `None` where neither does.
///
/// # Errors
/// Those of the splits and of `run`.
pub(crate) fn split_and_run(a: &Body, b: &Body, run: impl Fn(&Body, &Body) -> Result<Option<Body>>) -> Result<Option<Option<Body>>> {
    let (split_a, split_b) = (seams_split(a)?, seams_split(b)?);
    if split_a.is_none() && split_b.is_none() {
        return Ok(None);
    }
    let Some(made) = run(split_a.as_ref().unwrap_or(a), split_b.as_ref().unwrap_or(b))? else { return Ok(Some(None)) };
    let mut history = made.history().cloned();
    for (k, split) in [&split_a, &split_b].into_iter().enumerate() {
        if let Some(split) = split {
            let over = made.clone().with_checked_history(history, &counts_with(k, split, [a, b], [&split_a, &split_b]));
            history = through(&over, k, split.history());
        }
    }
    let made = made.with_checked_history(history, &crate::record::counts(&[a, b]));
    Ok(Some(Some(without_the_splits(made, [a, b])?)))
}

/// The counts of the operands the history is over before operand `k` is put back: those before
/// `k` are back already.
fn counts_with(k: usize, split: &Body, whole: [&Body; 2], splits: [&Option<Body>; 2]) -> Vec<(usize, usize)> {
    let now: Vec<&Body> = whole
        .into_iter()
        .zip(splits)
        .enumerate()
        .map(|(i, (whole, other))| {
            if i < k {
                whole
            } else if i == k {
                split
            } else {
                other.as_ref().unwrap_or(whole)
            }
        })
        .collect();
    crate::record::counts(&now)
}

/// `body` with every cylinder split in two halves whose seam it touches a flat face along, and
/// that face along the line; its history is over `[body]`. `None` where there is none.
fn seams_split(body: &Body) -> Result<Option<Body>> {
    if body.is_mesh() {
        return Ok(None);
    }
    let mut now: Option<Body> = None;
    // A split cylinder has no seam: each turn has one touching seam fewer.
    for _ in 0..body.face_count() {
        let of = now.as_ref().unwrap_or(body);
        let rec = crate::native::brep_record(of)?;
        let Some((faces, plane)) = touching_seam(&rec) else { break };
        let Some((split, _)) = crate::splitface::split_if_crossed(of, &faces, &SplitTool::Plane(plane))? else { break };
        now = Some(match &now {
            Some(before) => {
                let history = through(&split, 0, before.history());
                split.with_checked_history(history, &crate::record::counts(&[body]))
            }
            None => split,
        });
    }
    Ok(now)
}

/// A cylinder's straight seam that a flat face touches: the cylinder with those flat faces, and
/// the plane through the seam and the axis.
fn touching_seam(rec: &Brep) -> Option<(Vec<usize>, Plane)> {
    let point = |v: u32| rec.vertices.get(v as usize).map(|v| Vec3::from(v.point));
    let mut uses: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    let mut corners: Vec<BTreeSet<u32>> = Vec::new();
    for f in 0..rec.faces.len() {
        let mut at = BTreeSet::new();
        for u in
            rec.faces.get(f)?.loops.iter().flat_map(|l| if let solidcore_record::brep::Loop::Edges { edges } = l { edges.as_slice() } else { &[] })
        {
            uses.entry(u.edge).or_default().push(f);
            at.extend(rec.edges.get(u.edge as usize)?.vertices);
        }
        corners.push(at);
    }
    let near = |p: Vec3, q: Vec3| (p - q).length() <= rec.tolerance;
    for (e, fs) in &uses {
        let [f, g] = fs[..] else { continue };
        let Some(Surf::Cylinder { o, a, r, .. }) = surf_of(rec, f).filter(|_| f == g) else { continue };
        let Some([p, q]) = rec.edges.get(*e as usize).and_then(|e| Some([point(e.vertices[0])?, point(e.vertices[1])?])) else { continue };
        if (q - p).cross(a).length() > rec.tolerance || near(p, q) {
            continue;
        }
        let Some(out) = ((p - o) - a * (p - o).dot(a)).normalized() else { continue };
        let touches = |g: usize| {
            let Some(Surf::Plane { n, d }) = surf_of(rec, g) else { return false };
            let has = |end: Vec3| corners.get(g).is_some_and(|c| c.iter().filter_map(|v| point(*v)).any(|v| near(v, end)));
            // tangent: the axis lies a radius from the plane, all along the seam
            let axis = |end: Vec3| ((n.dot(end - out * r) - d).abs() - r).abs() <= rec.tolerance;
            axis(p) && axis(q) && has(p) && has(q)
        };
        let walls: Vec<usize> = (0..rec.faces.len()).filter(|&g| g != f && touches(g)).collect();
        if !walls.is_empty() {
            let faces = std::iter::once(f).chain(walls).collect();
            return Some((faces, Plane { origin: p, x: a, y: out }));
        }
    }
    None
}

/// `made`, the boolean of `whole` split at their touching seams, with the pieces of one face of
/// theirs joined again that lie side by side. Where they do not join, `made` as it is.
fn without_the_splits(made: Body, whole: [&Body; 2]) -> Result<Body> {
    let Some(history) = made.history() else { return Ok(made) };
    let rec = crate::native::brep_record(&made)?;
    let origins: Vec<BTreeSet<(usize, usize)>> = history
        .faces
        .iter()
        .map(|f| {
            f.origins.iter().filter_map(|o| if let FaceOrigin::Face { operand, face, .. } = o { Some((*operand, *face)) } else { None }).collect()
        })
        .collect();
    let mut uses: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for f in 0..rec.faces.len() {
        for e in crate::offset::face_edges(&rec, f) {
            uses.entry(e).or_default().push(f);
        }
    }
    let one_face = |a: usize, b: usize| matches!((origins.get(a), origins.get(b)), (Some(a), Some(b)) if !a.is_disjoint(b));
    let drawn: Vec<Vec<Vec3>> = whole.iter().flat_map(|b| b.split_keep().iter().cloned()).collect();
    let splits: Vec<usize> = uses
        .iter()
        .filter(|(_, fs)| matches!(fs[..], [a, b] if a != b && one_face(a, b)))
        .filter(|(e, _)| !crate::heal::on_split_line(&crate::heal::edge_points(&rec, **e), &drawn))
        .map(|(e, _)| *e as usize)
        .collect();
    if splits.is_empty() {
        return Ok(made);
    }
    match guard("boolean", || crate::body::planar_regularize::merge_edges_by_index(&made, &splits)) {
        Ok(Some((joined, history))) => {
            let joined = joined.with_checked_history(Some(history), &crate::record::counts(&[&made]));
            let history = through(&joined, 0, made.history());
            Ok(joined.with_checked_history(history, &crate::record::counts(&whole)))
        }
        Err(e) if solidcraft_smlib::stop::current().is_some_and(|s| s.is_stopped()) => Err(e),
        Ok(None) | Err(_) => Ok(made),
    }
}

#[cfg(test)]
mod tests {
    use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2, Vec3};

    use crate::{Body, BoolOp, boolean, box_solid};

    /// A 26 x 19 x 7 block with a hole of radius 4 through it that touches the side y = 0 at
    /// x = 11, both from one profile: the hole's circle starts at the contact.
    fn touching() -> Body {
        let outer = Loop2::polygon(&[(0.0, 0.0), (11.0, 0.0), (26.0, 0.0), (26.0, 19.0), (0.0, 19.0)].map(|(x, y)| Vec2::new(x, y)));
        let round = Seg2::Arc { center: Vec2::new(11.0, 4.0), radius: 4.0, start: -std::f64::consts::FRAC_PI_2, sweep: std::f64::consts::TAU };
        let hole = Loop2 { segs: vec![round] };
        crate::extrude(&Plane::XY, &[Region2 { outer, holes: vec![hole] }], 0.0, 7.0).unwrap().remove(0)
    }

    /// The area of x > 11 between y = 0 and `h` beside the hole.
    fn beside(h: f64, width: f64) -> f64 {
        let part = |y: f64| 0.5 * (y * (16.0 - y * y).sqrt() + 16.0 * (y / 4.0).asin());
        h * width - (part(h - 4.0) - part(-4.0))
    }

    /// Cut from the line on, through and blind; and across the line.
    #[test]
    fn a_cut_from_the_line_a_hole_touches_the_side_along_builds() {
        let body = touching();
        let volume = body.volume_at(1e-9).unwrap();
        for (from, to, taken, faces) in [
            (Vec3::new(11.0, -1.0, -1.0), Vec3::new(17.0, 3.0, 8.0), beside(3.0, 6.0) * 7.0, 10),
            (Vec3::new(11.0, -1.0, 4.0), Vec3::new(17.0, 3.0, 8.0), beside(3.0, 6.0) * 3.0, 12),
            (Vec3::new(5.0, -1.0, -1.0), Vec3::new(17.0, 3.0, 8.0), beside(3.0, 6.0) * 14.0, 12),
        ] {
            let cut = boolean(&body, &box_solid(from, to).unwrap(), BoolOp::Cut).unwrap().unwrap();
            assert!((volume - cut.volume_at(1e-9).unwrap() - taken).abs() < 1e-6, "{from:?}: {} for {taken}", volume - cut.volume_at(1e-9).unwrap());
            assert!(cut.history().is_some(), "{from:?}");
            // The body has 8 faces (the side y = 0 is two from the extrude on). Through and across,
            // no split is left; under the blind cut the hole still goes all round, in two halves.
            assert_eq!(cut.face_count(), faces, "{from:?}");
        }
    }
}
