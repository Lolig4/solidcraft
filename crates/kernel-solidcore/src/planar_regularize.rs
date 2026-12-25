//! Exact topological removal of construction-induced planar subdivisions.
//! Shared edge identity and complete construction lineage select the edges; SMLib joins the
//! faces either side of them where they are topological (`solidcraft_smlib::Brep::merge_faces`,
//! every other edge kept by a point at its middle).
use super::Body;
use crate::{KernelError, Result, guard};
use solidcore_ops::eval_curve::ExactCurve;
use solidcore_record::Vec3;
use solidcore_record::brep::{self};
use solidcraft_geom::Vec3Geom as _;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Points along edge `e` of `body` (ends and three inside), on the curve the body's kernel gives
/// ([`Body::edge_curve`]: the record's, for a body solidcore holds).
fn edge_points(body: &Body, e: usize) -> Vec<Vec3> {
    let Some(c) = body.edge_curve(e) else { return Vec::new() };
    let [t0, t1] = c.interval();
    (0..=4).filter_map(|k| c.point(t0 + (t1 - t0) * k as f64 / 4.0)).collect()
}

/// The point halfway along a record edge's interval.
fn edge_middle(e: &brep::Edge) -> Option<Vec3> {
    let [t0, t1] = e.interval;
    ExactCurve::read(e.parameters()).ok()?.point(0.5 * (t0 + t1))
}

fn failed(e: impl crate::Cause) -> KernelError {
    crate::smlib_error("SMLib planar regularization", e)
}

impl Body {
    pub(crate) fn regularize_certified_planar_faces(self) -> Result<Self> {
        if self.regularization_protected {
            return Ok(self);
        }
        let Some(sources) = self.face_sources() else { return Ok(self) };
        if sources.len() > 16_384 || self.paint().is_some_and(|p| !p.faces.is_empty()) {
            return Ok(self);
        }
        let split_points = self.split_keep().iter().try_fold(0usize, |sum, line| sum.checked_add(line.len()));
        let Some(split_points) = split_points.filter(|n| *n <= 65_536) else { return Ok(self) };
        let result = guard("certified planar topology regularization", || {
            if self.face_count() != sources.len() {
                return Ok(None);
            }
            let actual = super::planar_sources::actual_planes(&self)?;
            let at = super::planar_sources::Resolution::of(&self);
            let valid: Vec<_> = actual
                .iter()
                .zip(sources)
                .map(|(actual, s)| {
                    s.as_ref()
                        .and_then(super::planar_sources::certified_plane)
                        .filter(|p| actual.is_some_and(|actual| super::planar_sources::same_support(p, &actual, at)))
                })
                .collect();
            // Only two faces on one certified plane can be merged: with none, the record (made
            // for a body another kernel holds) is not read.
            // (Compared by their bits, a zero of either sign as zero, as `==` compares them.)
            let bits = |v: Vec3| [v.x, v.y, v.z].map(|c| (c + 0.0).to_bits());
            let mut seen = std::collections::HashSet::new();
            if !valid.iter().flatten().any(|p| !seen.insert((bits(p.origin), bits(p.x), bits(p.y)))) {
                return Ok(None);
            }
            // Read from the body's topology: a body another kernel holds gives its own.
            let topology = self.topology();
            let mut shell_of = vec![usize::MAX; topology.face_count()];
            for (k, shell) in topology.shells().into_iter().enumerate() {
                if let solidcraft_kernel_api::topology::TopoShell::Faces { faces, .. } = shell {
                    for (face, _) in faces {
                        if let Some(slot) = shell_of.get_mut(face as usize) {
                            *slot = k;
                        }
                    }
                }
            }
            // The edges between two faces of one shell on one certified plane, from one source,
            // off every authored split line.
            let mut eligible = Vec::new();
            let mut identity = 16_000_000usize;
            let mut work = 2_000_000usize;
            for k in 0..topology.edge_count() {
                let uses: Vec<_> = topology.edge_uses(k).into_iter().flatten().collect();
                let [ua, ub] = uses.as_slice() else { continue };
                let (a, b) = (ua.face as usize, ub.face as usize);
                if a == b || shell_of.get(a) != shell_of.get(b) {
                    continue;
                }
                let (Some(Some(pa)), Some(Some(pb))) = (valid.get(a), valid.get(b)) else { continue };
                if pa != pb {
                    continue;
                }
                let (Some(Some(sa)), Some(Some(sb))) = (sources.get(a), sources.get(b)) else { continue };
                let Some(cost) = super::planar_sources::descriptor_cost(sa)
                    .and_then(|a| super::planar_sources::descriptor_cost(sb).and_then(|b| a.checked_add(b)))
                else {
                    continue;
                };
                let Some(left) = identity.checked_sub(cost) else { return Ok(None) };
                identity = left;
                if sa != sb {
                    continue;
                }
                let Some(cost) = split_points.checked_mul(6).and_then(|n| n.checked_add(1)) else { return Ok(None) };
                let Some(left) = work.checked_sub(cost) else { return Ok(None) };
                work = left;
                if crate::heal::on_split_line(&edge_points(&self, k), self.split_keep()) {
                    continue;
                }
                eligible.push(k);
            }
            if eligible.is_empty() {
                return Ok(None);
            }
            // Joined by the kernel holding the body, when another does and joins them; else by
            // SMLib on the record.
            let merged = match self.held_merged(&eligible) {
                Some(merged) => merged,
                None => merge_edges(&self, &eligible),
            };
            // The join only tidies a body that is whole without it. Where it is refused (slivers
            // a wall's offset left beside a round cap), the body stays as the operation made it,
            // with its faces' sources. A crash or a stop is no refusal: it fails the operation.
            let (body, h) = match merged {
                Ok(Some(made)) => made,
                Err(e @ (KernelError::Internal(_) | KernelError::Stopped(_))) => return Err(e),
                Ok(None) | Err(_) => return Ok(None),
            };
            // Each face keeps the source of the first face it is made of.
            let mut metadata = 2_000_000usize;
            let mut output = Vec::with_capacity(h.faces.len());
            for f in &h.faces {
                let members: Vec<usize> =
                    f.origins.iter().filter_map(|o| if let crate::history::FaceOrigin::Face { face, .. } = o { Some(*face) } else { None }).collect();
                let source = members.iter().min().and_then(|m| sources.get(*m)).cloned().flatten();
                if let Some(s) = &source {
                    let Some(cost) = super::planar_sources::descriptor_cost(s) else { return Ok(None) };
                    let Some(left) = metadata.checked_sub(cost) else { return Ok(None) };
                    metadata = left;
                }
                output.push(source);
            }
            let body = body
                .with_color(self.color())
                .with_paint(self.paint().cloned())
                .with_split_lines(self.split_lines().cloned())
                .with_face_sources(Some(Arc::new(output)))
                .with_checked_history(Some(h), &crate::record::counts(&[&self]));
            // Over the operands of the operation that made `self`, as `self`'s history is.
            let history = crate::boolean_record::through(&body, 0, self.history());
            Ok(Some(Body { history: history.map(Arc::new), ..body }))
        })?;
        Ok(result.unwrap_or(self))
    }
}

/// `record` with each flat face of `onto` on the plane of the flat face it names: its frame
/// dropped square onto that plane. Its curves in the plane, its edges and its corners stay as
/// they are, so it is only for planes the body does not tell apart: `None` where an end of an
/// edge of such a face is farther from the plane than the body's tolerance, or a face is not flat.
pub(crate) fn laid_on_one_plane(record: &brep::Brep, onto: &BTreeMap<usize, usize>) -> Option<brep::Brep> {
    let v = |p: [f64; 3]| Vec3::from(p);
    let mut out = record.clone();
    for (&face, &other) in onto.iter().filter(|(face, other)| face != other) {
        let (origin, n) = match record.faces.get(other)?.surface {
            brep::Surface::Plane { origin, u_axis, v_axis } => (v(origin), v(u_axis).cross(v(v_axis)).normalized()?),
            brep::Surface::PlaneThrough { origin, u_point, v_point } => {
                (v(origin), (v(u_point) - v(origin)).cross(v(v_point) - v(origin)).normalized()?)
            }
            _ => return None,
        };
        let drop = |p: Vec3| p - n * (p - origin).dot(n);
        let face = out.faces.get_mut(face)?;
        for edge in face.loops.iter().flat_map(|l| if let brep::Loop::Edges { edges } = l { edges.as_slice() } else { &[] }) {
            for at in record.edges.get(edge.edge as usize)?.vertices {
                if (v(record.vertices.get(at as usize)?.point) - origin).dot(n).abs() > record.tolerance {
                    return None;
                }
            }
        }
        if face.nurbs.is_some() {
            return None;
        }
        let xyz = |p: Vec3| [p.x, p.y, p.z];
        match &mut face.surface {
            brep::Surface::Plane { origin: at, u_axis, v_axis } => {
                let flat = |a: Vec3| a - n * a.dot(n);
                let u = flat(v(*u_axis)).normalized()?;
                let w = flat(v(*v_axis));
                (*u_axis, *v_axis) = (xyz(u), xyz((w - u * w.dot(u)).normalized()?));
                *at = xyz(drop(v(*at)));
            }
            brep::Surface::PlaneThrough { origin: at, u_point, v_point } => {
                for p in [at, u_point, v_point] {
                    *p = xyz(drop(v(*p)));
                }
            }
            _ => return None,
        }
    }
    Some(out)
}

/// SMLib's join of the faces either side of `eligible` (record edges of `body`, sorted), every
/// other edge kept by a point at its middle: the result and its history over `[body]`. `None`
/// when it joins nothing: SMLib cannot tell the kept edges by their points, there are too many
/// of them, or no face count changes.
pub(crate) fn merge_edges(body: &Body, eligible: &[usize]) -> Result<Option<(Body, crate::history::History)>> {
    let record = body.kernel_record();
    // SMLib removes the topological edges and vertices but those under the points kept:
    // every edge not chosen (at its middle) stays.
    let keep: Vec<[f64; 3]> = record
        .edges
        .iter()
        .enumerate()
        .filter(|(k, _)| eligible.binary_search(k).is_err())
        .map(|(_, e)| edge_middle(e).map(|p| [p.x, p.y, p.z]))
        .collect::<Option<_>>()
        .ok_or_else(|| failed("an edge of the body has no middle point"))?;
    if keep.len() > solidcraft_smlib::MAX_POINTS {
        return Ok(None);
    }
    let (sb, ob) = crate::native::smlib_operand_ordered(body)?;
    let ob = ob.ok_or_else(|| failed("SMLib numbers the body's edges unlike its record"))?;
    let r = match sb.tagged(0).map_err(failed)?.merge_faces(&keep, (body.size() * 1e-6).max(1e-9)) {
        // A kept edge's middle is as near to a second edge as to its own: another edge
        // meets or lies on it there, such as a surface's edge on the split where it
        // crosses a face of the solid it was joined to (#15570). The points cannot name
        // the kept edges, so nothing is merged and the body stays as the operation made it.
        Err(solidcraft_smlib::Error::Ambiguous { .. }) => return Ok(None),
        r => r.map_err(failed)?,
    };
    merged_from(body, &ob, &r)
}

/// [`merge_edges`] with the kept edges named by their place in the body, not by a point: also
/// where a kept edge's middle lies on another edge, or there are more than SMLib takes points for.
pub(crate) fn merge_edges_by_index(body: &Body, eligible: &[usize]) -> Result<Option<(Body, crate::history::History)>> {
    let edges = body.kernel_record().edges.len();
    let keep: Vec<usize> = (0..edges).filter(|k| eligible.binary_search(k).is_err()).collect();
    let (sb, ob) = crate::native::smlib_operand_ordered(body)?;
    let ob = ob.ok_or_else(|| failed("SMLib numbers the body's edges unlike its record"))?;
    let keep = crate::heal::smlib_edges_for_record(&keep, edges, &ob);
    let r = sb.tagged(0).map_err(failed)?.merge_faces_keeping_edges(&keep).map_err(failed)?;
    merged_from(body, &ob, &r)
}

/// SMLib's join `r` of faces of `body`, checked, and its history over `[body]`; `None` where it
/// joined nothing.
fn merged_from(body: &Body, ob: &solidcraft_smlib::history::Order, r: &solidcraft_smlib::Brep) -> Result<Option<(Body, crate::history::History)>> {
    if r.counts().map_err(failed)?.first() == Some(&body.face_count()) {
        return Ok(None);
    }
    let check = r.check(solidcraft_smlib::CheckLevel::All).map_err(failed)?;
    if !check.is_valid() {
        return Err(failed(format!("SMLib's check refuses the result: {check}")));
    }
    let (merged, or) = crate::native::body_from_smlib_ordered(r)?;
    let or = or.ok_or_else(|| failed("the result's record is numbered unlike SMLib's body"))?;
    let h = r.history().map_err(failed)?.history(std::slice::from_ref(ob), &or).map_err(failed)?;
    Ok(Some((merged, h)))
}

impl Body {
    /// [`merge_edges`] asked of the kernel holding the body ([`solidcraft_kernel_api::HeldBody::merge_faces`]),
    /// when another kernel holds it (not solidcore's own form behind the loopback): the result
    /// held by that kernel, with its history renumbered and checked over `[self]`, and that
    /// history. `None` when no other kernel holds it, or it gives no topology to name the edges
    /// by or no answer: SMLib joins the record's faces then.
    fn held_merged(&self, eligible: &[usize]) -> Option<Result<Option<(Body, crate::history::History)>>> {
        if self.own().is_some() {
            return None;
        }
        let held = self.held_body()?;
        let ids: Vec<u64> = {
            let crate::body::RecordCell::Held(cell) = &self.record else { return None };
            let numbering = cell.numbering()?;
            eligible.iter().map(|&e| numbering.edge_id(e)).collect::<Option<_>>()?
        };
        let made = held.merge_faces(&ids)?;
        Some((|| {
            let Some(made) = made.map_err(KernelError::from)? else { return Ok(None) };
            let body = crate::adopt::made_of(made, &[self])?;
            let Some(h) = body.history().cloned() else {
                return Err(failed("the kernel's join of the faces gives no history"));
            };
            Ok(Some((body, h)))
        })())
    }
}
