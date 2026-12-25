//! Convex rounds whose ball rolls on over an earlier round's cylinder where the edge it rounds
//! does not run along it: the kernel finds the places and gives the ball's way over them in
//! closed form ([`solidcore::blend::rolls_on`]); this module holds the order of the steps and
//! computes no geometry of its own.
//!
//! - [`round_over_pinches`]: the cylinder comes to a point between two picked edges, which the
//!   executives refuse. The part's corner between the ball's sections on either side is taken out
//!   of a copy, what is left of the edges is rounded there, and what that round took off is taken
//!   off the part, with what the ball takes off on its way over the cylinder (and standing still
//!   after it), each built on a local model of the faces it touches.
//! - [`plan`] and [`trim`]: a picked edge ends where one of its faces goes on smoothly into the
//!   cylinder. Its round is made as before, ending square there; then what the ball takes off
//!   rolling on is taken off too.
//!
//! Either way a side of a tool left on the result, or a kink between two pieces of the round,
//! means the part is not as the local models have it, and the result is given up.

use solidcore::blend::fill_past_rim::Piece;
use solidcore::blend::rolls_on::{
    edges_passing, one_round, pinches, runs_on, Prism, Standing, Strip,
};
use solidcore::geom::attribute::{ids, Attribute, AttributeHandlers, Behavior};
use solidcore::{EdgeId, EntityRef, FaceId, Vec3};
use solidcore_record::{Loop2, Plane, Region2, Seg2, Vec2};

use super::{
    blend_expect, blend_impl_in, done, Blend, BlendOptions, Blended, Corners, InTurn, SplitEnds,
};
use crate::boolean::boolean_with;
use crate::measure::PointClass;
use crate::session::with_body;
use crate::{Body, BooleanOp, Error, Result};

/// The attribute id of [`Mark`]; below every other of a blend's own.
const MARK_ID: u64 = ids::USER_1 - 11;

/// What a face of a tool, or of the rounded body, is on the result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mark {
    /// The round's, made along the edges.
    Made,
    /// The round's, made by the ball on its way over the cylinder or standing still.
    Rolled,
    /// A tool's own side: none is left on the result.
    Side,
}

impl AttributeHandlers for Mark {}

fn a3(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

fn r3(v: Vec3) -> solidcore_record::Vec3 {
    solidcore_record::Vec3::new(v.x, v.y, v.z)
}

fn v2(q: [f64; 2]) -> Vec2 {
    Vec2::new(q[0], q[1])
}

fn prism(p: &Prism) -> Result<Body> {
    let segs = p
        .outline
        .iter()
        .map(|piece| match *piece {
            Piece::Line { a, b } => Seg2::Line { a: v2(a), b: v2(b) },
            Piece::Arc {
                center,
                radius,
                start,
                sweep,
            } => Seg2::Arc {
                center: v2(center),
                radius,
                start,
                sweep,
            },
        })
        .collect();
    let [origin, x, y] = p.frame;
    crate::prism::extrude_planar_regions(
        &Plane {
            origin: r3(origin),
            x: r3(x),
            y: r3(y),
        },
        &[Region2 {
            outer: Loop2 { segs },
            holes: Vec::new(),
        }],
        p.levels[0],
        p.levels[1],
    )
}

/// Marks the faces `at` of `body`, by index.
fn mark(body: &Body, at: &[usize], as_: Mark) -> Result<()> {
    with_body("blend_rolls_on", body, |_, b| {
        let faces = b.face_list().to_vec();
        for f in at.iter().filter_map(|&i| faces.get(i)) {
            b.add_attribute(
                EntityRef::Face(*f),
                Attribute::application(MARK_ID, Behavior::Copy, as_),
            )?;
        }
        Ok(Ok::<_, Error>(()))
    })?
}

/// Each face of `body` with its first mark, the marks taken off.
fn take_marks(body: &Body) -> Result<Vec<(FaceId, Option<Mark>)>> {
    with_body("blend_rolls_on", body, |_, b| {
        let mut out = Vec::new();
        for f in b.face_list().to_vec() {
            let mut found = None;
            let mut handles = Vec::new();
            for (h, a) in b.entity_attributes(EntityRef::Face(f)) {
                if a.attribute_id() == MARK_ID {
                    found = found.or_else(|| a.application_value::<Mark>().copied());
                    handles.push(h);
                }
            }
            for h in handles {
                b.remove_attribute(EntityRef::Face(f), h)?;
            }
            out.push((f, found));
        }
        Ok(Ok::<_, Error>(out))
    })?
}

/// `tool` with every face that is none of the round's marked as a side of the tool's own.
fn sided(tool: Body) -> Result<Body> {
    let sides: Vec<usize> = with_body("blend_rolls_on", &tool, |_, b| {
        Ok(Ok::<_, Error>(
            b.face_list()
                .iter()
                .enumerate()
                .filter(|&(_, &f)| {
                    !b.entity_attributes(EntityRef::Face(f))
                        .iter()
                        .any(|(_, a)| a.attribute_id() == MARK_ID)
                })
                .map(|(i, _)| i)
                .collect(),
        ))
    })??;
    mark(&tool, &sides, Mark::Side)?;
    Ok(tool)
}

/// `from` less each of `tools`; `None` where nothing is left.
fn less(from: Body, tools: impl IntoIterator<Item = Result<Body>>) -> Result<Option<Body>> {
    let mut out = from;
    for tool in tools {
        let Some(cut) = crate::boolean::boolean(out, tool?, BooleanOp::Subtract)? else {
            return Ok(None);
        };
        out = cut;
    }
    Ok(Some(out))
}

/// What rounding the edges `at` of `body` by `radius` takes off it, the round's faces marked
/// `as_`. `None` where the round is refused or takes nothing off.
fn taken_by_round(
    body: Body,
    at: &[usize],
    radius: f64,
    as_: Mark,
    options: BlendOptions,
    split: SplitEnds,
) -> Result<Option<Body>> {
    let rounded = body.copy()?;
    let inner = BlendOptions {
        judge: None,
        ..options
    };
    let sizes = vec![radius; at.len()];
    let made = match blend_impl_in(
        &rounded,
        None,
        Blend::Round,
        at,
        &sizes,
        &[],
        &[],
        Corners::Filled,
        inner,
        InTurn::Yes,
        split,
    ) {
        Ok(made) => made.made,
        Err(e @ (Error::Cancelled | Error::OutOfFuel { .. })) => return Err(e),
        Err(_) => return Ok(None),
    };
    mark(&rounded, &made, as_)?;
    crate::boolean::boolean(body, rounded, BooleanOp::Subtract)
}

/// The tool of `strip`, for a ball of radius `radius`.
fn strip_tool(
    strip: &Strip,
    radius: f64,
    options: BlendOptions,
    split: SplitEnds,
) -> Result<Option<Body>> {
    let Some(model) = less(prism(&strip.sector)?, [prism(&strip.past_plane)])? else {
        return Ok(None);
    };
    let at = passing(&model, strip.edge, strip.tolerance)?;
    if at.len() != 1 {
        return Ok(None);
    }
    let Some(taken) = taken_by_round(model, &at, radius, Mark::Rolled, options, split)? else {
        return Ok(None);
    };
    less(taken, strip.past_ends.iter().map(prism))?
        .map(sided)
        .transpose()
}

/// The tool of a ball of radius `radius` standing still.
fn standing_tool(ball: &Standing, radius: f64) -> Result<Option<Body>> {
    let Some(cone) = less(prism(&ball.cube)?, ball.past_sides.iter().map(prism))? else {
        return Ok(None);
    };
    let sphere = crate::body::make_sphere([0.0; 3], radius)?;
    sphere.transform(&crate::affine::from_frame(
        r3(ball.centre),
        ball.axes.map(r3),
    ))?;
    let faces = with_body("blend_rolls_on", &sphere, |_, b| {
        Ok(Ok::<_, Error>(b.face_list().len()))
    })??;
    mark(&sphere, &(0..faces).collect::<Vec<_>>(), Mark::Rolled)?;
    less(cone, [Ok(sphere)])?.map(sided).transpose()
}

/// The edges of `body` that pass `p`, by index in its edge list.
fn passing(body: &Body, p: Vec3, tolerance: f64) -> Result<Vec<usize>> {
    with_body("blend_rolls_on", body, |k, b| {
        let found = edges_passing(k, b, p, tolerance)?;
        let all = b.edge_list();
        Ok(Ok::<_, Error>(
            found
                .iter()
                .filter_map(|e| all.iter().position(|a| a == e))
                .collect(),
        ))
    })?
}

/// `body` less each of `tools`, and its faces the round made (those marked so on `body` and on
/// the tools). `None` where a tool's own side is left on it, none of the ball's way is, or the
/// pieces of the round do not meet smoothly.
fn taken_off(
    body: Body,
    tools: Vec<Body>,
    options: BlendOptions,
) -> Result<Option<(Body, Vec<usize>)>> {
    let solids = body.solid_count()?;
    let expect = with_body("blend_rolls_on", &body, |k, b| {
        Ok(Ok::<_, Error>(
            blend_expect(k, b, options.contract)?.judged_by(options.judge),
        ))
    })??;
    let mut out = body;
    for tool in tools {
        let Some(cut) = boolean_with(out, tool, BooleanOp::Subtract, options.contract)? else {
            return Ok(None);
        };
        out = cut;
    }
    if out.solid_count()? != solids {
        return Ok(None);
    }
    let marks = take_marks(&out)?;
    if marks.iter().any(|(_, m)| *m == Some(Mark::Side)) {
        return Ok(None);
    }
    let rolled: Vec<FaceId> = marks
        .iter()
        .filter(|(_, m)| *m == Some(Mark::Rolled))
        .map(|(f, _)| *f)
        .collect();
    let round: Vec<FaceId> = marks
        .iter()
        .filter(|(_, m)| m.is_some())
        .map(|(f, _)| *f)
        .collect();
    if rolled.is_empty() {
        return Ok(None);
    }
    let made = with_body("blend_rolls_on", &out, |k, b| {
        if !one_round(k, b, &rolled, &round)? {
            return Ok(Ok(None));
        }
        if let Err(e) = done(k, b, expect, options.contract)? {
            return Ok(Err(e));
        }
        Ok(Ok(Some(
            b.face_list()
                .iter()
                .enumerate()
                .filter(|(_, f)| round.contains(f))
                .map(|(i, _)| i)
                .collect::<Vec<_>>(),
        )))
    })??;
    Ok(made.map(|made| (out, made)))
}

/// `body` copied, with `order` on the copy and how often the body had been open to change.
fn copied(body: &Body, order: Option<&crate::Order>) -> Result<(Body, Option<crate::Order>, u64)> {
    Ok(if let Some(o) = order {
        let (copy, order, seen) = body.copy_counted_with_order(o)?;
        (copy, Some(order), seen)
    } else {
        let (copy, seen) = body.copy_counted()?;
        (copy, None, seen)
    })
}

/// `edges` of a body whose order is `order` (or its own list `all`).
fn picked(order: Option<&crate::Order>, all: &[EdgeId], edges: &[usize]) -> Option<Vec<EdgeId>> {
    let list = order.map_or(all, |o| o.edges.as_slice());
    edges.iter().map(|&i| list.get(i).copied()).collect()
}

/// The convex round of `each` (one radius) on the edges at `edges` of `body` (through `order`),
/// refused where a cylinder comes to a point between two of them, built as the module says.
/// `body` takes the result; the faces the round made, by index in its face list. `None`, `body`
/// untouched, where the kernel plans no such place or a step does not come out as planned.
///
/// # Errors
/// A stop, the kernel's from the steps, and [`Error::ChangedMeanwhile`] where `body` changed
/// while this was built.
pub(super) fn round_over_pinches(
    body: &Body,
    order: Option<&crate::Order>,
    edges: &[usize],
    each: &[f64],
    options: BlendOptions,
    split: SplitEnds,
) -> Result<Option<Vec<usize>>> {
    let Some(&radius) = each.first() else {
        return Ok(None);
    };
    if each.iter().any(|&r| r != radius) {
        return Ok(None);
    }
    let (part, copy_order, seen) = copied(body, order)?;
    let planned = with_body("blend_rolls_on", &part, |k, b| {
        let all = b.edge_list().to_vec();
        match picked(copy_order.as_ref(), &all, edges) {
            Some(picked) => Ok(Ok::<_, Error>(pinches(k, b, &picked, radius)?)),
            None => Ok(Ok(None)),
        }
    })??;
    let Some(plan) = planned else {
        return Ok(None);
    };
    // the part without its corners at the pinches, and what is left of the picked edges there
    let mut blocks = Vec::with_capacity(plan.at.len());
    for pinch in &plan.at {
        blocks.push(prism(&pinch.block)?);
    }
    let Some(rest) = less(part.copy()?, blocks.iter().map(Body::copy))? else {
        return Ok(None);
    };
    let mut left: Vec<usize> = Vec::new();
    for sampled in plan.edges.iter().filter(|e| !e.taken) {
        for &p in &sampled.points {
            let mut taken = false;
            for block in &blocks {
                taken = taken || block.classify_point(a3(p))? != PointClass::Outside;
            }
            if taken {
                continue;
            }
            let found = passing(&rest, p, plan.tolerance)?;
            if found.is_empty() {
                return Ok(None);
            }
            for e in found {
                if !left.contains(&e) {
                    left.push(e);
                }
            }
        }
    }
    let mut tools = Vec::with_capacity(1 + plan.at.len());
    if !left.is_empty() {
        let Some(tool) = taken_by_round(rest, &left, radius, Mark::Made, options, split)? else {
            return Ok(None);
        };
        tools.push(sided(tool)?);
    }
    for pinch in &plan.at {
        let Some(tool) = strip_tool(&pinch.strip, radius, options, split)? else {
            return Ok(None);
        };
        // one tool for the ball's whole way at the pinch: taken off one after the other, the
        // second would meet the part in the first one's cap, a face the part does not have
        let tool = match &pinch.standing {
            None => Some(tool),
            Some(ball) => match standing_tool(ball, radius)? {
                Some(still) => crate::boolean::boolean(tool, still, BooleanOp::Union)?,
                None => None,
            },
        };
        let Some(tool) = tool else {
            return Ok(None);
        };
        tools.push(tool);
    }
    let Some((out, made)) = taken_off(part, tools, options)? else {
        return Ok(None);
    };
    // nothing of the picked edges is left
    for p in plan.edges.iter().flat_map(|e| &e.points) {
        if out.classify_point(a3(*p))? != PointClass::Outside {
            return Ok(None);
        }
    }
    if !body.take_from_unchanged(&out, seen) {
        return Err(Error::ChangedMeanwhile);
    }
    Ok(Some(made))
}

/// Where a round's ball rolls on past the ends of its edges, and the copy of its body that the
/// round is made and trimmed on: a stop at any point of either leaves the body as it came in.
pub(super) struct Planned {
    /// The copy.
    pub(super) body: Body,
    /// The caller's order on the copy, where it gave one.
    pub(super) order: Option<crate::Order>,
    /// What the ball takes off past the ends, at least one.
    strips: Vec<Strip>,
    /// The round's radius.
    radius: f64,
    /// How often the body had been open to change when it was copied.
    seen: u64,
}

impl Planned {
    /// Puts the copy, rounded, in the place of `body`, the one it was made of.
    ///
    /// # Errors
    /// [`Error::ChangedMeanwhile`], `body` untouched, where another call changed it meanwhile.
    pub(super) fn install(&self, body: &Body) -> Result<()> {
        if body.take_from_unchanged(&self.body, self.seen) {
            Ok(())
        } else {
            Err(Error::ChangedMeanwhile)
        }
    }
}

/// Where the ball of the round of `sizes` (one radius) on the edges at `edges` of `body` (through
/// `order`) rolls on past their ends. `None` where it does nowhere, and where the plan fails: the
/// round then stays as it is made. `body` is unchanged.
///
/// # Errors
/// A stop; [`Error::ChangedMeanwhile`] where another call changed `body` meanwhile.
pub(super) fn plan(
    body: &Body,
    order: Option<&crate::Order>,
    edges: &[usize],
    sizes: &[f64],
) -> Result<Option<Planned>> {
    let Some(&radius) = sizes.first() else {
        return Ok(None);
    };
    if !(radius.is_finite() && radius > 0.0) || sizes.iter().any(|&r| r != radius) {
        return Ok(None);
    }
    let failed = crate::session::failed_so_far();
    let on_copy = || {
        let (copy, copy_order, planned_on) = copied(body, order)?;
        let strips = with_body("blend_rolls_on", &copy, |k, b| {
            let all = b.edge_list().to_vec();
            match picked(copy_order.as_ref(), &all, edges) {
                Some(picked) => Ok(Ok::<_, Error>(runs_on(k, b, &picked, radius)?)),
                None => Ok(Ok(Vec::new())),
            }
        })??;
        if strips.is_empty() {
            return Ok(None);
        }
        // planning may have built trims on the first copy
        let (copy, copy_order, seen) = copied(body, order)?;
        if seen != planned_on {
            return Err(Error::ChangedMeanwhile);
        }
        Ok(Some(Planned {
            body: copy,
            order: copy_order,
            strips,
            radius,
            seen,
        }))
    };
    match on_copy() {
        Err(e @ (Error::Cancelled | Error::OutOfFuel { .. } | Error::ChangedMeanwhile)) => Err(e),
        Err(_) => {
            crate::session::failure_back(failed);
            Ok(None)
        }
        planned => planned,
    }
}

/// The rounded `planned.body` less what the ball takes off past the ends, and `blended` with its
/// faces' indices on the result. `None`, the body untouched, where that does not come out as
/// planned.
///
/// # Errors
/// The kernel's from the steps; the contract's refusals of `options`; [`Error::ChangedMeanwhile`]
/// where another call changed the body meanwhile.
pub(super) fn trim(
    planned: &Planned,
    blended: &Blended,
    options: BlendOptions,
) -> Result<Option<Blended>> {
    let (out, seen) = planned.body.copy_counted()?;
    let mut tools = Vec::with_capacity(planned.strips.len());
    for strip in &planned.strips {
        let Some(tool) = strip_tool(strip, planned.radius, options, SplitEnds::No)? else {
            return Ok(None);
        };
        tools.push(tool);
    }
    mark(&out, &blended.made, Mark::Made)?;
    let Some((out, made)) = taken_off(out, tools, options)? else {
        return Ok(None);
    };
    if !planned.body.take_from_unchanged(&out, seen) {
        return Err(Error::ChangedMeanwhile);
    }
    Ok(Some(Blended {
        made,
        ..blended.clone()
    }))
}
