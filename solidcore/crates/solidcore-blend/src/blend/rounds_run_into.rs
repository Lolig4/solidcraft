//! The rounds a round built on its own runs on into (not upstream, #37198).
//!
//! A round that overflows its faces is built before the others asked with it. It ends at its
//! edge's vertices and is carried on straight past them, so where another asked edge continues its
//! own there along other faces (a leaning side, then a narrow arc), it can take that edge whole and
//! leave behind what the edge's own round would have taken. [`rounds_run_into`] names such edges.

use std::collections::HashSet;

use crate::blend::blend_refusal::chains_among;
use crate::blend::fillet_executive::session::BAND_CHAIN_TANGENCY;
use crate::blend::fillet_solver::p5::is_concave_edge;
use crate::curve::curve::CurveKind;
use crate::error::Result;
use crate::kernel::Kernel;
use crate::math::Vec3;
use crate::topology::{edge, vertex, Brep, EdgeId, FaceId};

/// The picks (by their places in `edges`) that do not go first and that a round going first runs on
/// into tangentially ([`chains_among`]), no smaller than it, along other faces (#37198). A round
/// going first ends at such a pick's vertex and is carried on straight past it. Where that takes
/// the pick whole, what it takes is not what the pick's own round does, whose ball turns with the
/// pick's faces. A pick between the same two faces, or on the same line, is the same round run
/// on, and one of a smaller size can lie in the larger round.
///
/// # Errors
/// Those of the topology lookups.
pub fn rounds_run_into(
    k: &Kernel,
    b: &mut Brep,
    edges: &[EdgeId],
    sizes: &[f64],
    goes_first: &[bool],
) -> Result<Vec<usize>> {
    let chains = chains_among(k, b, edges, BAND_CHAIN_TANGENCY)?;
    let picks: Vec<(EdgeId, f64, bool, usize)> = edges
        .iter()
        .zip(sizes)
        .zip(goes_first)
        .zip(chains)
        .map(|(((&e, &size), &first), chain)| (e, size, first, chain))
        .collect();
    let mut found = Vec::new();
    for (i, &(e, size, first, chain)) in picks.iter().enumerate() {
        if first {
            continue;
        }
        let mut turns = false;
        for &(lead, lead_size, lead_first, lead_chain) in &picks {
            if !lead_first || lead_chain != chain {
                continue;
            }
            if size < lead_size || same_round_run_on(k, b, lead, e)? {
                turns = false;
                break;
            }
            turns = true;
        }
        if turns {
            found.push(i);
        }
    }
    Ok(found)
}

/// Whether edges `a` and `b` of one chain lie between the same two faces, or are both straight
/// along one direction: a round of one, carried on past its end, is the other's.
///
/// # Errors
/// Those of the topology lookups.
fn same_round_run_on(k: &Kernel, body: &Brep, a: EdgeId, b: EdgeId) -> Result<bool> {
    let faces = |e: EdgeId| -> Result<HashSet<FaceId>> {
        Ok(edge::faces(body, e, None)?.into_iter().collect())
    };
    if faces(a)? == faces(b)? {
        return Ok(true);
    }
    let direction = |e: EdgeId| -> Result<Option<Vec3>> {
        let Some(curve) = edge::curve(body, e)? else {
            return Ok(None);
        };
        if !matches!(curve.kind(), CurveKind::Line(_)) {
            return Ok(None);
        }
        let interval = edge::interval(body, e)?;
        let run =
            curve.evaluate_point(k, interval.max())? - curve.evaluate_point(k, interval.min())?;
        Ok(run.unitize().ok())
    };
    Ok(match (direction(a)?, direction(b)?) {
        (Some(a), Some(b)) => a.cross(b).length() <= BAND_CHAIN_TANGENCY,
        _ => false,
    })
}

/// Whether three of the rounds meet at a corner of the body that is theirs alone (a vertex of
/// three edges, all asked, of one size and convexity), one or two of them going first. The ball
/// that touches the corner's three faces lies in all three rounds, and closes the corner only
/// where they are built together: a round going first is carried on past the vertex, and what it
/// leaves of the corner is no longer one.
///
/// # Errors
/// Those of the topology lookups.
pub fn rounds_share_corner(
    k: &Kernel,
    b: &mut Brep,
    edges: &[EdgeId],
    sizes: &[f64],
    goes_first: &[bool],
) -> Result<bool> {
    for (&lead, &first) in edges.iter().zip(goes_first) {
        if !first {
            continue;
        }
        for v in edge::vertices(b, lead, None)?.into_iter().flatten() {
            let around: HashSet<EdgeId> = vertex::edges(b, v, None)?.into_iter().collect();
            let mut met = Vec::new();
            for ((&e, &size), &first) in edges.iter().zip(sizes).zip(goes_first) {
                if around.contains(&e) {
                    met.push((e, size, first));
                }
            }
            let [(a, size, first), rest @ ..] = met.as_slice() else {
                continue;
            };
            if around.len() != 3
                || met.len() != 3
                || rest.iter().any(|(_, s, _)| s != size)
                || rest.iter().all(|(_, _, f)| f == first)
            {
                continue;
            }
            let concave = is_concave_edge(k, b, *a)?;
            let mut alike = true;
            for (e, _, _) in rest {
                alike &= is_concave_edge(k, b, *e)? == concave;
            }
            if alike {
                return Ok(true);
            }
        }
    }
    Ok(false)
}
