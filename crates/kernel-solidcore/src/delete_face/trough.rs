//! The end wall of a blind trough, deleted: the trough closes.
//!
//! A trough is a pocket of one section, sunk into a flat face and running straight from the
//! deleted end wall to the far one. The neighbours of the end wall, extended, only make the trough
//! longer or shorter: they meet nowhere on the way. What closes the gap is the trough gone, the
//! face it is sunk into running on over it. Where the far end is a wall of the trough's own, the
//! extension finds that by itself; where the far end belongs to a wall that rises above the
//! opening, that wall has to lose the part below it, which no extension does. So the trough's air
//! is filled: a slab between the two ends and under the opening, less the body, is that air
//! exactly, whatever its section.

use super::*;

/// What bounds the trough beside its deleted end wall.
struct Trough {
    /// The end wall's plane: its normal points into the trough.
    end: (Vec3, f64),
    /// The plane of the face the trough is sunk into.
    opening: (Vec3, f64),
    /// The faces that run along the trough.
    walls: BTreeSet<usize>,
    /// The flat faces the walls end on.
    far: BTreeSet<usize>,
    /// How far they are from the end wall.
    length: f64,
}

fn at(p: Vec3, (n, d): (Vec3, f64)) -> f64 {
    n.dot(p) - d
}

/// Points along the edges of the faces `del`.
fn outline(rec: &Brep, del: &BTreeSet<usize>) -> Vec<Vec3> {
    del.iter().flat_map(|&f| crate::offset::face_edges(rec, f)).flat_map(|e| crate::heal::edge_points(rec, e)).collect()
}

/// The trough whose end wall is `del`, flat faces on one plane; `None` where `del` is not that:
/// every kept face beside it must run straight away from it, either a wall (the end wall lies in
/// front of it, or inside a hollow cylinder) or a face on the one plane the trough opens in, and
/// all walls must end on flat faces that face the end wall at one distance.
fn trough(rec: &Brep, del: &BTreeSet<usize>, size: f64, tol: f64) -> Option<Trough> {
    let plane = |f: usize| match surf_of(rec, f) {
        Some(Surf::Plane { n, d }) => Some((n, d)),
        _ => None,
    };
    let end = plane(*del.first()?)?;
    let alike = |a: (Vec3, f64), b: (Vec3, f64)| (a.0 - b.0).length() * size <= tol && (a.1 - b.1).abs() <= tol;
    if !del.iter().all(|&f| plane(f).is_some_and(|p| alike(p, end))) {
        return None;
    }
    let mut beside: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for f in 0..rec.faces.len() {
        for e in crate::offset::face_edges(rec, f) {
            beside.entry(e).or_default().push(f);
        }
    }
    let ends = |e: u32| -> Option<[Vec3; 2]> {
        let [a, b] = rec.edges.get(e as usize)?.vertices;
        let p = |v: u32| rec.vertices.get(v as usize).map(|v| Vec3::from(v.point));
        Some([p(a)?, p(b)?])
    };
    let corners =
        |f: usize| -> Option<Vec<Vec3>> { crate::offset::face_edges(rec, f).into_iter().map(ends).collect::<Option<Vec<_>>>().map(|p| p.concat()) };
    // Points along the end wall's edges: the corners of a round section lie on the opening alone.
    let section = outline(rec, del);
    let mut walls = BTreeSet::new();
    let mut opening: Option<(Vec3, f64)> = None;
    for across in beside.values().filter(|fs| fs.iter().any(|f| del.contains(f)) && !fs.iter().all(|f| del.contains(f))) {
        let [a, b] = across[..] else {
            return None;
        };
        let g = if del.contains(&a) { b } else { a };
        match surf_of(rec, g)? {
            Surf::Plane { n, d } if n.dot(end.0).abs() * size <= tol => {
                if section.iter().all(|&p| at(p, (n, d)) >= -tol) {
                    walls.insert(g);
                } else if section.iter().all(|&p| at(p, (n, d)) <= tol) && opening.is_none_or(|o| alike(o, (n, d))) {
                    opening.get_or_insert((n, d));
                } else {
                    return None;
                }
            }
            Surf::Cylinder { a, convex: false, .. } if a.cross(end.0).length() * size <= tol => {
                walls.insert(g);
            }
            _ => return None,
        }
    }
    let opening = opening?;
    let mut length: f64 = 0.0;
    for &w in &walls {
        length = corners(w)?.into_iter().map(|p| at(p, end)).fold(length, f64::max);
    }
    if length <= tol {
        return None;
    }
    let mut far = BTreeSet::new();
    for &w in &walls {
        for e in crate::offset::face_edges(rec, w) {
            let run = ends(e)?.map(|p| at(p, end));
            if !run.iter().all(|&s| s.abs() <= tol || (s - length).abs() <= tol) {
                return None;
            }
            if run.iter().all(|&s| (s - length).abs() <= tol) {
                for &g in beside.get(&e)?.iter().filter(|&&g| g != w) {
                    if !alike(plane(g)?, (end.0 * -1.0, -(end.1 + length))) {
                        return None;
                    }
                    far.insert(g);
                }
            }
        }
    }
    // The far end is a wall that runs on past the opening, in its own face or in one on its plane
    // beside it. A pocket within its own faces is not a trough: one wall or the floor of it is
    // refused, and goes only with all of it, as a grown pick ([`super::Growth::Lump`]).
    let past = |f: usize| corners(f).is_some_and(|c| c.into_iter().any(|p| at(p, opening) > tol));
    let on_far_plane = |f: usize| plane(f).is_some_and(|p| alike(p, (end.0 * -1.0, -(end.1 + length))));
    let runs_on = far
        .iter()
        .any(|&f| past(f) || crate::offset::face_edges(rec, f).iter().filter_map(|e| beside.get(e)).flatten().any(|&g| on_far_plane(g) && past(g)));
    if !runs_on {
        return None;
    }
    (!walls.is_empty() && !far.is_empty()).then_some(Trough { end, opening, walls, far, length })
}

/// The body with the blind trough closed whose end wall `faces` are, `None` where they are not
/// that or a step of it fails. Every claim is checked on what the booleans make: the air is the
/// end wall's area times the trough's length, the body gains just that, the end wall and the walls
/// are gone, every other face is still there (a far face only if it was more than the trough's
/// end), and no face is new.
pub(super) fn heal(body: &Body, faces: &[usize]) -> Result<Option<Body>> {
    let rec = crate::native::brep_record(body)?;
    let del: BTreeSet<usize> = faces.iter().copied().collect();
    let size = body.size().max(1e-9);
    let tol = size * 1e-6;
    let Some(t) = trough(&rec, &del, size, tol) else { return Ok(None) };
    // A step the stop cut short gives the stop, not a heal that did not fit.
    let none = |why: &str| {
        log::debug!("delete_faces: the trough does not close: {why}");
        if stopped() { Err(crate::watch::cancelled_error("Delete Face")) } else { Ok(None) }
    };
    let Some(&first) = del.first() else { return Ok(None) };
    // The slab, wider and deeper than the section: what it holds beside the trough is material,
    // or another cavity, a lump of its own.
    let across = t.end.0.cross(t.opening.0);
    let outline = outline(&rec, &del);
    let reach = |dir: Vec3| outline.iter().map(|&p| dir.dot(p)).fold(f64::NEG_INFINITY, f64::max);
    let margin = 0.05 * (reach(across) + reach(across * -1.0)).max(reach(t.opening.0) + reach(t.opening.0 * -1.0));
    let sides = [
        (t.end.0, t.end.1 + t.length),
        (t.end.0 * -1.0, -t.end.1),
        t.opening,
        (t.opening.0 * -1.0, reach(t.opening.0 * -1.0) + margin),
        (across, reach(across) + margin),
        (across * -1.0, reach(across * -1.0) + margin),
    ]
    .map(|(n, d)| crate::HalfSpace { n, d });
    let Ok((slab, _)) = crate::polyhedron::convex_polyhedron_sides(&sides) else { return none("no slab") };
    let Ok(Some(cavities)) = crate::boolean(&slab, body, crate::BoolOp::Cut) else { return none("the slab less the body") };
    let inside = crate::surface_untrim::face_point(body, first)? + t.end.0 * (0.5 * t.length);
    let mut air = None;
    for lump in cavities.lumps()? {
        if lump.classify_point(inside)? == crate::PointClass::Inside {
            air = Some(lump);
        }
    }
    let Some(air) = air else { return none("no air in front of the end wall") };
    let mut area = 0.0;
    for &f in &del {
        let Some(a) = body.face_area(f)? else { return Ok(None) };
        area += a;
    }
    let gained = air.measured_volume()?;
    if (gained - area * t.length).abs() > 1e-6 * gained {
        return none("the air is not the end wall's section over the length");
    }
    let Ok(Some(result)) = crate::boolean(body, &air, crate::BoolOp::Union) else { return none("the union") };
    let before = body.measured_volume()?;
    if (result.measured_volume()? - before - gained).abs() > 1e-6 * gained + 1e-12 * before {
        return none("the union adds more or less than the air");
    }
    let Some(history) = result.history() else { return Ok(None) };
    let mut there: BTreeSet<usize> = BTreeSet::new();
    for f in &history.faces {
        let from: Vec<usize> = f
            .origins
            .iter()
            .filter(|o| operand_of(o) == Some(0))
            .filter_map(|o| match *o {
                FaceOrigin::Face { face, .. } => Some(face),
                _ => None,
            })
            .collect();
        if from.is_empty() {
            return none("a face neither the body's nor beside it");
        }
        there.extend(from);
    }
    let goes = |f: usize| del.contains(&f) || t.walls.contains(&f);
    if (0..rec.faces.len()).any(|f| if goes(f) { there.contains(&f) } else { !there.contains(&f) && !t.far.contains(&f) }) {
        return none("a wall stands, or another face went");
    }
    match checked_locally(body, &result) {
        Ok(None) => {}
        Err(e) if stopped() => return Err(e),
        Ok(Some(_)) | Err(_) => return Ok(None),
    }
    on_neighbours(body, result, |_| None)
}
