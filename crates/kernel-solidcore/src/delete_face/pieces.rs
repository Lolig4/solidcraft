//! The pieces of a flat face that a body has in several, joined to one face again.
//!
//! Two extrudes of one sketch line, or a cut and the join that fills it, leave a flat wall in
//! pieces on planes a hair apart. The kernel's own join ([`merge_edges_by_index`]) takes only planes that
//! coincide to a ten-thousandth of the faces' tolerance, so such pieces stay. Here they are first
//! laid on one plane ([`laid_on_one_plane`]).

use std::collections::{BTreeMap, BTreeSet};

use cad_geom::surf::Surf;
use solidcore_record::Vec3;
use solidcore_record::brep::Brep;
use solidcraft_geom::Vec3Geom as _;

use super::{stopped, surf_of};
use crate::body::planar_regularize::{laid_on_one_plane, merge_edges_by_index};
use crate::{Body, Result, guard};

/// Flat faces that are each split into several, and what joins them.
pub(crate) struct SplitPieces {
    /// The edges between two pieces of one face, sorted.
    seams: Vec<usize>,
    /// Every piece, and the piece of its face whose plane it goes onto.
    onto: BTreeMap<usize, usize>,
}

impl SplitPieces {
    /// The pieces of the faces `rec` has in several, spread from `from` over every edge between
    /// two flat faces on one plane that `seam` takes. Of each face, the first piece `target`
    /// takes gives the plane; `None` where nothing is split or a face has no such piece.
    fn spread(
        rec: &Brep,
        size: f64,
        from: &BTreeSet<usize>,
        seam: impl Fn(usize, usize, usize) -> bool,
        target: impl Fn(usize) -> bool,
    ) -> Option<SplitPieces> {
        let tol = (size * 1e-7).max(1e-9) * 100.0;
        let flat: Vec<Option<Surf>> = (0..rec.faces.len()).map(|f| surf_of(rec, f).filter(|s| matches!(s, Surf::Plane { .. }))).collect();
        let on_one = |a: usize, b: usize| match (flat.get(a), flat.get(b)) {
            (Some(Some(a)), Some(Some(b))) => a.same(b, tol),
            _ => false,
        };
        let mut uses: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for f in 0..rec.faces.len() {
            for e in crate::offset::face_edges(rec, f) {
                uses.entry(e).or_default().push(f);
            }
        }
        let joints: Vec<(usize, usize, usize)> = uses
            .iter()
            .filter_map(|(e, fs)| if let [a, b] = fs[..] { Some((*e as usize, a, b)) } else { None })
            .filter(|&(_, a, b)| a != b && on_one(a, b))
            .collect();
        let mut onto = BTreeMap::new();
        let mut seams = BTreeSet::new();
        for &start in from {
            if onto.contains_key(&start) {
                continue;
            }
            let mut face = vec![start];
            let mut next = 0;
            while let Some(&f) = face.get(next) {
                next += 1;
                for &(e, a, b) in &joints {
                    if (a == f || b == f) && seam(e, a, b) {
                        let other = if a == f { b } else { a };
                        if !face.contains(&other) {
                            face.push(other);
                        }
                    }
                }
            }
            if face.len() > 1 {
                let to = face.iter().copied().filter(|f| target(*f)).min()?;
                seams.extend(joints.iter().filter(|(_, a, b)| face.contains(a) && face.contains(b)).map(|(e, ..)| *e));
                onto.extend(face.into_iter().map(|f| (f, to)));
            }
        }
        (!seams.is_empty()).then(|| SplitPieces { seams: seams.into_iter().collect(), onto })
    }

    /// The faces of a body of `faces` faces with these joined.
    fn joined_count(&self, faces: usize) -> usize {
        faces - self.onto.iter().filter(|(piece, to)| piece != to).count()
    }
}

/// The split flat faces the faces `del` are pieces of, up to the pieces beside them that are not in
/// `del`. `None` where some face of `del` is not joined, through others, to a piece that is not.
pub(crate) fn of_faces(rec: &Brep, del: &BTreeSet<usize>, size: f64) -> Option<SplitPieces> {
    let split = SplitPieces::spread(rec, size, del, |_, a, b| del.contains(&a) || del.contains(&b), |f| !del.contains(&f))?;
    del.iter().all(|f| split.onto.contains_key(f)).then_some(split)
}

/// The split flat faces beside the edges `picks` where one of their splits ends at a corner two
/// of the picks share. A split along a line drawn on purpose (`keep`) is none, and a wall split
/// only elsewhere is left as it is.
pub(crate) fn at_corners(rec: &Brep, picks: &[usize], size: f64, keep: &[Vec<Vec3>]) -> Option<SplitPieces> {
    let picked: BTreeSet<usize> = picks.iter().copied().collect();
    let ends = |e: usize| rec.edges.get(e).map(|e| e.vertices);
    let mut met: BTreeMap<u32, usize> = BTreeMap::new();
    for &e in &picked {
        for v in ends(e).into_iter().flatten() {
            *met.entry(v).or_default() += 1;
        }
    }
    let beside: BTreeSet<usize> =
        (0..rec.faces.len()).filter(|&f| crate::offset::face_edges(rec, f).iter().any(|e| picked.contains(&(*e as usize)))).collect();
    let on_purpose = |e: usize| crate::heal::on_split_line(&crate::heal::edge_points(rec, e as u32), keep);
    let at_corner = |e: &usize| ends(*e).into_iter().flatten().any(|v| met.get(&v).is_some_and(|n| *n > 1));
    let mut found: Option<SplitPieces> = None;
    for wall in beside {
        if found.as_ref().is_some_and(|f| f.onto.contains_key(&wall)) {
            continue;
        }
        let wall = SplitPieces::spread(rec, size, &BTreeSet::from([wall]), |e, _, _| !picked.contains(&e) && !on_purpose(e), |_| true);
        let Some(wall) = wall.filter(|w| w.seams.iter().any(at_corner)) else { continue };
        if wall.seams.iter().any(|e| picked.contains(e) || on_purpose(*e)) {
            continue;
        }
        let found = found.get_or_insert_with(|| SplitPieces { seams: Vec::new(), onto: BTreeMap::new() });
        found.seams.extend(wall.seams);
        found.seams.sort_unstable();
        found.onto.extend(wall.onto);
    }
    found
}

/// `body` with the pieces `split` joined, as they are or else laid on one plane first; its history
/// is over `[body]`. `None` where they do not join.
///
/// # Errors
/// The stop, where one cut the join short.
pub(crate) fn join(body: &Body, rec: &Brep, split: &SplitPieces) -> Result<Option<Body>> {
    let faces = split.joined_count(rec.faces.len());
    let merged = |of: &Body| match guard("joining split faces", || merge_edges_by_index(of, &split.seams)) {
        Ok(joined) => {
            log::debug!("split faces: {} faces joined to {:?}, {faces} expected", rec.faces.len(), joined.as_ref().map(|(b, _)| b.face_count()));
            Ok(joined.filter(|(joined, _)| joined.face_count() == faces))
        }
        Err(e) if stopped() => Err(e),
        Err(e) => {
            log::debug!("the pieces of a split face do not join: {e}");
            Ok(None)
        }
    };
    let joined = match merged(body)? {
        Some(joined) => Some(joined),
        None => match laid_on_one_plane(rec, &split.onto).map(Body::from_record) {
            Some(Ok(flat)) => merged(&flat)?,
            Some(Err(e)) => {
                log::debug!("split faces: laid on one plane, the body does not hold: {e}");
                None
            }
            None => {
                log::debug!("split faces: the pieces' planes are farther apart than the body's tolerance");
                None
            }
        },
    };
    Ok(joined.map(|(joined, history)| joined.with_checked_history(Some(history), &crate::record::counts(&[body])).inherit_split_lines(&[body])))
}

/// Whether `healed` is `body` with the pieces `gone` of its split faces taken over by the others:
/// no other face went, every corner is one of `body`'s, and the volume is the same, both to the
/// distance the pieces' planes are apart at the pieces' own corners.
pub(crate) fn shape_stays(body: &Body, rec: &Brep, split: &SplitPieces, gone: &BTreeSet<usize>, healed: &Body) -> Result<bool> {
    if healed.face_count() + gone.len() != rec.faces.len() {
        return Ok(false);
    }
    let point = |v: u32| rec.vertices.get(v as usize).map(|v| Vec3::from(v.point));
    let (mut apart, mut area) = (0.0f64, 0.0);
    for (piece, to) in &split.onto {
        area += body.face_area(*piece)?.unwrap_or(f64::INFINITY);
        for (corners, plane) in [(piece, to), (to, piece)] {
            let Some(Surf::Plane { n, d }) = surf_of(rec, *plane) else { return Ok(false) };
            for e in crate::offset::face_edges(rec, *corners) {
                let ends = rec.edges.get(e as usize).map(|e| e.vertices).into_iter().flatten();
                apart = ends.filter_map(point).map(|p| (p.dot(n) - d).abs()).fold(apart, f64::max);
            }
        }
    }
    // Beside the planes' distance, the noise of a coordinate and of the measured volume.
    let near = 2.0 * apart + 1e-9 * body.size().max(1e-9);
    let volume = body.measured_volume()?;
    let old: Vec<Vec3> = rec.vertices.iter().map(|v| Vec3::from(v.point)).collect();
    let healed_rec = crate::native::brep_record(healed)?;
    let in_place = healed_rec.vertices.iter().all(|v| old.iter().any(|q| (Vec3::from(v.point) - *q).length() <= near));
    Ok(in_place && (healed.measured_volume()? - volume).abs() <= 2.0 * apart * area + 1e-9 * volume.abs())
}
