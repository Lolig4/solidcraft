//! A ball that rolls on over an earlier round's cylinder where the edge it rounds does not run
//! along it.
//!
//! Not upstream (solidcore's). The foot of a wall is rounded (a concave cylinder C between the
//! floor and the wall), and a part is then cut or rounded so that C touches the edge to round
//! only at a vertex, or not at all past it. A ball of the new round still rolls on C there: its
//! contact leaves the face before, crosses C's own width, and goes on to the face after. A
//! blend whose sections stand across the picked edges has no face C to stand on. Two such places
//! are planned here, each with one plane face P the ball keeps touching all along:
//!
//! - [`pinches`]: two picked edges run on into one another at a vertex, P on one side, and on the
//!   other the faces F and T, which C joins smoothly: C comes to a point at the vertex. The ball
//!   passes from F over C to T. Where T is a round of the ball's own radius the ball then stands
//!   still, held by P, C and T, until it touches the next edge's face A;
//! - [`runs_on`]: a picked edge between two planes ends where its face B goes on smoothly into C,
//!   and the face the edge ends on closes the corner there in a cusp (all of the edges leave the
//!   end in one direction). The ball rolls on over C until that face has cut it off.
//!
//! In both the ball's centre runs where C's axis carried out to `rho + r` meets P carried in by
//! `r`: a closed form ([`Rolling`]). What it takes off is what a round of the edge of C and P
//! takes off a local model of the two alone ([`Strip`]), between the ball's sections at the ends
//! of its way over C. Standing still, it takes off the cone of its three contacts, less the ball
//! ([`Standing`]).
//!
//! Every kind is read exactly ([`exact_implicit_of`]); an end or a contact that is not where the
//! closed form has it plans nothing.

use crate::blend::chamfer_side::{outward, SIDES_CHAIN_TURN};
use crate::blend::fill_past_rim::{any_square_to, exact_implicit_of, Piece};
use crate::blend::fillet_solver::p5::is_concave_edge;
use crate::math::det;
use crate::query::edge_turn::turn_at;
use crate::surface::implicit::Implicit;
use crate::topology::edgeuse::{p1 as eu1, p3 as eu3};
use crate::topology::{edge, face, vertex, EdgeId, FaceId, VertexId};
use crate::{Brep, Kernel, Point3, Result, Vec3};

/// How far a length may be off its closed form, in sizes of the ball and the cylinder.
const NEAR: f64 = 1e-6;

/// The angle (radians) within which directions agree and faces run smoothly into one another.
const ALIGNED: f64 = 1e-6;

/// How near an edge of a body made from the part lies to the sample of the part's edge it
/// carries, in radii of the ball.
const FIND: f64 = 1e-4;

/// Samples taken along an edge, evenly in its parameter, between its ends.
const SAMPLES: usize = 15;

/// The least sine between the plane P and the cylinder's axis: below it the edge of the two
/// runs along the cylinder, not across.
const ACROSS: f64 = 0.1;

/// A prism: `outline` in the frame (origin, unit `x`, unit `y`), from one level to the other
/// along `x` × `y`.
#[derive(Debug, Clone, PartialEq)]
pub struct Prism {
    /// The origin and the unit `x` and `y`.
    pub frame: [Vec3; 3],
    /// The outline, counter-clockwise.
    pub outline: Vec<Piece>,
    /// The levels, the lower first.
    pub levels: [f64; 2],
}

/// What a ball rolling over the cylinder and the plane takes off, as steps: `sector` less
/// `past_plane` is the local model; that less its round of the edge through `edge`, less
/// `past_ends`, is what is taken.
#[derive(Debug, Clone, PartialEq)]
pub struct Strip {
    /// The material outside the cylinder, about the ball's way over it.
    pub sector: Prism,
    /// What lies outside the plane.
    pub past_plane: Prism,
    /// A point of the edge of the cylinder and the plane.
    pub edge: Point3,
    /// How near to it that edge lies.
    pub tolerance: f64,
    /// What lies past the ball's sections at the start and at the end of its way.
    pub past_ends: [Prism; 2],
}

/// What a ball standing still takes off: `cube` less each of `past_sides`, less the ball.
#[derive(Debug, Clone, PartialEq)]
pub struct Standing {
    /// The ball's centre.
    pub centre: Point3,
    /// A cube about the centre, past the corner.
    pub cube: Prism,
    /// What lies outside the cone of the three contacts.
    pub past_sides: [Prism; 3],
    /// The ball's own x, y and z axes: its seam runs from pole to pole through x, on the far side
    /// from the contacts, and the poles are square to the middle of them. An edge of the piece the
    /// ball leaves never runs on the seam or a hair beside it, wherever the part lies.
    pub axes: [Vec3; 3],
}

/// One vertex where the cylinder comes to a point between two picked edges.
#[derive(Debug, Clone, PartialEq)]
pub struct Pinch {
    /// The part's corner between the ball's sections before and after: with it taken away, what
    /// is left of the picked edges ends square on its two sides.
    pub block: Prism,
    /// What the ball takes off on its way over the cylinder.
    pub strip: Strip,
    /// What it takes off standing still after it.
    pub standing: Option<Standing>,
}

/// A picked edge as [`pinches`] samples it.
#[derive(Debug, Clone, PartialEq)]
pub struct Sampled {
    /// Points along the edge, its ends left out.
    pub points: Vec<Point3>,
    /// Whether the blocks take it whole but for a rest the next edge's round takes (the edge of
    /// a round of the ball's own radius).
    pub taken: bool,
}

/// The picked edges' pinches.
#[derive(Debug, Clone, PartialEq)]
pub struct Pinches {
    /// Each pinch, at least one.
    pub at: Vec<Pinch>,
    /// The picked edges, in the order given.
    pub edges: Vec<Sampled>,
    /// How near an edge must come to a sample to be the one it was taken from.
    pub tolerance: f64,
}

/// The way of a ball of radius `r` over a concave cylinder, touching a plane.
#[derive(Debug, Clone, Copy)]
struct Rolling {
    /// A point of the cylinder's axis.
    o: Vec3,
    /// Its unit axis.
    a: Vec3,
    /// Its radius.
    rho: f64,
    /// The ball's radius.
    r: f64,
    /// The plane's outward unit normal.
    n: Vec3,
    /// A point of the plane.
    p: Vec3,
    /// The unit direction from the axis to the contact the way starts at.
    x: Vec3,
    /// `a` × `x`.
    y: Vec3,
    /// The sense the contact turns in about the axis, 1 or -1.
    sense: f64,
}

impl Rolling {
    /// The direction from the axis to the contact at the angle `q`.
    fn out(&self, q: f64) -> Vec3 {
        let (s, c) = det::sin_cos(q);
        self.x * c + self.y * s
    }

    /// The point `radius` off the axis at the angle `q`, on the plane carried in by `inset`.
    fn on_plane(&self, radius: f64, q: f64, inset: f64) -> Vec3 {
        let at = self.o + self.out(q) * radius;
        at + self.a * ((self.n.dot(self.p - at) - inset) / self.n.dot(self.a))
    }

    fn centre(&self, q: f64) -> Vec3 {
        self.on_plane(self.rho + self.r, q, self.r)
    }

    /// The contact on the plane.
    fn on_p(&self, q: f64) -> Vec3 {
        self.centre(q) + self.n * self.r
    }

    /// The contact on the cylinder.
    fn on_c(&self, q: f64) -> Vec3 {
        self.centre(q) - self.out(q) * self.r
    }

    /// The unit direction the centre moves in: the section's normal.
    fn onward(&self, q: f64) -> Option<Vec3> {
        let (s, c) = det::sin_cos(q);
        let turn = self.y * c - self.x * s;
        let t = turn - self.a * (self.n.dot(turn) / self.n.dot(self.a));
        t.unitize().ok().map(|t| t * self.sense)
    }

    /// The unit direction in the section and the plane, from the contact to the edge.
    fn edgeward(&self, q: f64) -> Option<Vec3> {
        let d = self.onward(q)?.cross(self.n).unitize().ok()?;
        Some(if d.dot(self.out(q)) > 0.0 {
            d * -1.0
        } else {
            d
        })
    }

    /// How far from the contact on the plane the section meets the edge of plane and cylinder.
    fn edge_at(&self, q: f64) -> Option<f64> {
        let d = self.edgeward(q)?;
        let m = self.on_p(q) - self.o;
        let (mr, dr) = (m - self.a * m.dot(self.a), d - self.a * d.dot(self.a));
        let (l, h, c) = (dr.dot(dr), mr.dot(dr), mr.dot(mr) - self.rho * self.rho);
        let under = h * h - l * c;
        if !(l > 0.0 && c > 0.0 && h < 0.0 && under > 0.0) {
            return None;
        }
        Some((-h - under.sqrt()) / l)
    }

    /// The angle of `p` about the axis, within half a turn of `q`.
    fn angle_near(&self, p: Vec3, q: f64) -> f64 {
        let v = p - self.o;
        let turn = std::f64::consts::TAU;
        let at = det::atan2(v.dot(self.y), v.dot(self.x)) - q;
        q + at - turn * (at / turn).round()
    }

    /// What the ball takes off between the angles 0 and `end`.
    fn strip(&self, end: f64) -> Option<Strip> {
        let across = self.n.dot(self.a).abs();
        if across < ACROSS {
            return None;
        }
        let (mut lo, mut hi) = (end.min(0.0), end.max(0.0));
        for q in [0.0, end] {
            let edge = self.on_p(q) + self.edgeward(q)? * self.edge_at(q)?;
            for p in [self.on_p(q), edge] {
                let at = self.angle_near(p, q);
                lo = lo.min(at);
                hi = hi.max(at);
            }
        }
        (lo, hi) = (lo - 0.4, hi + 0.4);
        if hi - lo > 5.0 {
            return None;
        }
        let outer = self.rho + 3.0 * self.r;
        let at = |radius: f64, q: f64| {
            let (s, c) = det::sin_cos(q);
            [radius * c, radius * s]
        };
        let arc = |radius: f64, start: f64, sweep: f64| Piece::Arc {
            center: [0.0; 2],
            radius,
            start,
            sweep,
        };
        let outline = vec![
            Piece::Line {
                a: at(self.rho, lo),
                b: at(outer, lo),
            },
            arc(outer, lo, hi - lo),
            Piece::Line {
                a: at(outer, hi),
                b: at(self.rho, hi),
            },
            arc(self.rho, hi, lo - hi),
        ];
        // the plane's levels over the sector, and the ball's room behind it
        let along = self.n.dot(self.a);
        let middle = self.n.dot(self.p - self.o) / along;
        let lean = outer * (1.0 - along * along).max(0.0).sqrt() / across;
        let (behind, before) = (lean + 3.0 * self.r / across, lean + 0.5 * self.r);
        let levels = if along > 0.0 {
            [middle - behind, middle + before]
        } else {
            [middle - before, middle + behind]
        };
        let reach = 4.0 * (2.0 * outer + levels[1] - levels[0]);
        let edge = self.on_plane(self.rho, 0.5 * end, 0.0);
        Some(Strip {
            sector: Prism {
                frame: [self.o, self.x, self.y],
                outline,
                levels,
            },
            past_plane: past(edge, self.n, reach)?,
            edge,
            tolerance: FIND * self.r,
            past_ends: [
                past(self.centre(0.0), self.onward(0.0)? * -1.0, reach)?,
                past(self.centre(end), self.onward(end)?, reach)?,
            ],
        })
    }
}

/// What lies past the plane through `p` square to the unit `n`, on its side, as far as `reach`.
fn past(p: Vec3, n: Vec3, reach: f64) -> Option<Prism> {
    Some(Prism {
        frame: frame(p, n)?,
        outline: polygon(&[
            [-reach, -reach],
            [reach, -reach],
            [reach, reach],
            [-reach, reach],
        ]),
        levels: [0.0, reach],
    })
}

/// The frame at `p` whose `x` × `y` is the unit `n`.
fn frame(p: Vec3, n: Vec3) -> Option<[Vec3; 3]> {
    let x = any_square_to(n).ok()?;
    Some([p, x, n.cross(x)])
}

fn polygon(points: &[[f64; 2]]) -> Vec<Piece> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| Piece::Line { a, b })
        .collect()
}

/// The convex hull of `points`, counter-clockwise, without points on its sides within `flat`
/// (an area).
fn hull(mut points: Vec<[f64; 2]>, flat: f64) -> Vec<[f64; 2]> {
    points.sort_by(|p, q| p[0].total_cmp(&q[0]).then(p[1].total_cmp(&q[1])));
    let half = |points: &mut dyn Iterator<Item = [f64; 2]>| {
        let mut out: Vec<[f64; 2]> = Vec::new();
        for p in points {
            while let [.., a, b] = out.as_slice() {
                let turn = (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
                if turn > flat {
                    break;
                }
                out.pop();
            }
            out.push(p);
        }
        out.pop();
        out
    };
    let mut lower = half(&mut points.iter().copied());
    lower.extend(half(&mut points.iter().rev().copied()));
    lower
}

/// A concave cylinder face: a point of its axis, the unit axis and the radius.
fn cylinder(k: &Kernel, b: &Brep, f: FaceId) -> Result<Option<(Vec3, Vec3, f64)>> {
    Ok(match exact_implicit_of(k, b, f)? {
        Some(Implicit::Cone {
            origin,
            axis,
            radius,
            tan_angle,
        }) if tan_angle == 0.0 && radius > 0.0 => Some((origin, axis, radius)),
        _ => None,
    })
}

/// The outward unit normal of the face `f` at the middle of its edge `e`, and that point.
fn normal_at(k: &Kernel, b: &mut Brep, e: EdgeId, f: FaceId) -> Result<Option<(Vec3, Point3)>> {
    let Some(u) = edge::edgeuse_of_face(b, e, Some(f))? else {
        return Ok(None);
    };
    let t = b.edge(e)?.interval.evaluate(0.5);
    let (_, n) = outward(k, b, u, t)?;
    Ok(point_at(k, b, e, 0.5)?.map(|p| (n, p)))
}

/// The plane of the face `f`, whose edge `e` is: its outward unit normal and a point.
fn plane(k: &Kernel, b: &mut Brep, e: EdgeId, f: FaceId) -> Result<Option<(Vec3, Point3)>> {
    let Some(Implicit::Plane { normal, .. }) = exact_implicit_of(k, b, f)? else {
        return Ok(None);
    };
    Ok(normal_at(k, b, e, f)?.map(|(n, p)| {
        let sign = if normal.dot(n) < 0.0 { -1.0 } else { 1.0 };
        (normal * sign, p)
    }))
}

/// The point the fraction `s` along the edge `e`'s parameters.
fn point_at(k: &Kernel, b: &Brep, e: EdgeId, s: f64) -> Result<Option<Point3>> {
    let rec = b.edge(e)?;
    let t = rec.interval.evaluate(s);
    rec.curve
        .as_ref()
        .map(|c| c.evaluate_point(k, t))
        .transpose()
}

#[allow(clippy::cast_precision_loss)] // a handful of samples
fn samples(k: &Kernel, b: &Brep, e: EdgeId) -> Result<Vec<Point3>> {
    let mut out = Vec::with_capacity(SAMPLES);
    for i in 1..=SAMPLES {
        out.extend(point_at(k, b, e, i as f64 / (SAMPLES + 1) as f64)?);
    }
    Ok(out)
}

/// The edge at `v` between the faces `f` and `g`, where it is the only one.
fn between(b: &Brep, v: VertexId, f: FaceId, g: FaceId) -> Result<Option<EdgeId>> {
    let mut found = None;
    for e in distinct(vertex::edges(b, v, None)?) {
        let on = distinct(edge::faces(b, e, None)?);
        if on.len() == 2 && on.contains(&f) && on.contains(&g) {
            if found.is_some() {
                return Ok(None);
            }
            found = Some(e);
        }
    }
    Ok(found)
}

fn distinct<T: Ord>(mut of: Vec<T>) -> Vec<T> {
    of.sort_unstable();
    of.dedup();
    of
}

/// Whether the faces of the edge `e` run smoothly into one another: their outward normals agree at
/// points spread along it. Sampled, not certified over the whole edge
/// ([`crate::query::tangent_edge::tangent_all_along`]): along a fitted round's side that takes
/// minutes, and what is asked here is which of two shapes an edge has, not how smooth it is.
fn smooth(k: &Kernel, b: &mut Brep, e: EdgeId) -> Result<bool> {
    for u in edge::edgeuses(b, e, None, None)? {
        if eu1::face(b, u)?.is_some() && eu1::uv_trim_curve(b, u)?.0.is_none() {
            eu3::get_or_create_uv_trim_curve(k, b, u, false, false, true)?.status?;
        }
    }
    let uses: Vec<_> = edge::faces(b, e, None)?
        .into_iter()
        .map(|f| edge::edgeuse_of_face(b, e, Some(f)))
        .collect::<Result<_>>()?;
    let &[Some(u), Some(v)] = uses.as_slice() else {
        return Ok(false);
    };
    for s in [0.05, 0.25, 0.5, 0.75, 0.95] {
        let t = b.edge(e)?.interval.evaluate(s);
        let (m, n) = (outward(k, b, u, t)?.1, outward(k, b, v, t)?.1);
        if m.dot(n) <= 0.0 || m.cross(n).length() > 1e3 * ALIGNED {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `f` runs straight on from `e` at `v`: by the turn a tangent chain runs on with. Two
/// arcs that touch at `v` only within the tolerance turn there by the root of what they miss by.
fn runs_straight(k: &Kernel, b: &Brep, e: EdgeId, f: EdgeId, v: VertexId) -> Result<bool> {
    Ok(turn_at(k, b, e, f, v)?.is_some_and(|t| t < SIDES_CHAIN_TURN))
}

fn end_other_than(b: &Brep, e: EdgeId, v: VertexId) -> Result<Option<VertexId>> {
    let ends = [edge::start_vertex(b, e)?, edge::end_vertex(b, e)?];
    Ok(ends.into_iter().flatten().find(|&w| w != v))
}

/// Whether the edge `e` passes `p` within `tol`.
fn passes(k: &Kernel, b: &Brep, e: EdgeId, p: Point3, tol: f64) -> Result<bool> {
    Ok(crate::query::edge::closest_point(k, b, e, p)?.is_some_and(|c| c.distance <= tol))
}

/// The edges of `b` that pass `p` within `tol`.
///
/// # Errors
/// The kernel's errors measuring the point from the edges' curves.
pub fn edges_passing(k: &Kernel, b: &Brep, p: Point3, tol: f64) -> Result<Vec<EdgeId>> {
    let mut out = Vec::new();
    for e in b.edge_list().to_vec() {
        if b.edge(e)?.curve.is_some() && passes(k, b, e, p, tol)? {
            out.push(e);
        }
    }
    Ok(out)
}

/// The way over the cylinder face `c`, whose contact starts on its straight edge `line`, touching
/// the plane (`n`, `p`), and how far the face reaches round the axis from there: `None` where the
/// face is no concave cylinder, or lies to both sides of the line.
fn rolling(
    k: &Kernel,
    b: &mut Brep,
    c: FaceId,
    line: EdgeId,
    (n, p): (Vec3, Vec3),
    r: f64,
) -> Result<Option<(Rolling, f64)>> {
    let Some((o, a, rho)) = cylinder(k, b, c)? else {
        return Ok(None);
    };
    let Some((inward, foot)) = normal_at(k, b, line, c)? else {
        return Ok(None);
    };
    let v = foot - o;
    let Ok(x) = (v - a * v.dot(a)).unitize() else {
        return Ok(None);
    };
    // the material outside the cylinder
    if inward.dot(x) > -0.5 {
        return Ok(None);
    }
    let mut way = Rolling {
        o,
        a,
        rho,
        r,
        n,
        p,
        x,
        y: a.cross(x),
        sense: 1.0,
    };
    let near = NEAR * (rho + r);
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for e in distinct(face::p4::edges(b, c, None, false, None)?) {
        for s in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let Some(q) = point_at(k, b, e, s)? else {
                return Ok(None);
            };
            let at = way.angle_near(q, 0.0);
            if e == line && at.abs() * rho > near {
                return Ok(None);
            }
            lo = lo.min(at);
            hi = hi.max(at);
        }
    }
    let reach = if -lo * rho <= near {
        hi
    } else if hi * rho <= near {
        way.sense = -1.0;
        lo
    } else {
        return Ok(None);
    };
    Ok((reach.abs() * rho > near).then_some((way, reach)))
}

/// Where the picked edges of a convex round of radius `r` run on into one another at a vertex a
/// concave cylinder comes to a point in between them, and what builds the round there. `None`
/// where there is no such vertex, or one whose closed form does not hold.
///
/// # Errors
/// The kernel's errors reading and measuring the part.
pub fn pinches(k: &Kernel, b: &mut Brep, picked: &[EdgeId], r: f64) -> Result<Option<Pinches>> {
    let mut at = Vec::new();
    let mut taken = Vec::new();
    let mut seen: Vec<VertexId> = Vec::new();
    for (i, &e) in picked.iter().enumerate() {
        for &f in picked.iter().skip(i + 1) {
            for v in [edge::start_vertex(b, e)?, edge::end_vertex(b, e)?]
                .into_iter()
                .flatten()
            {
                if seen.contains(&v)
                    || !(edge::start_vertex(b, f)? == Some(v) || edge::end_vertex(b, f)? == Some(v))
                {
                    continue;
                }
                let Some((c, first, second)) = pointed_between(k, b, [e, f], v)? else {
                    continue;
                };
                seen.push(v);
                let Some((pinch, whole)) = pinch(k, b, picked, (first, second), c, v, r)? else {
                    return Ok(None);
                };
                at.push(pinch);
                taken.extend(whole);
            }
        }
    }
    if at.is_empty() {
        return Ok(None);
    }
    let mut edges = Vec::with_capacity(picked.len());
    for &e in picked {
        if is_concave_edge(k, b, e)? {
            return Ok(None);
        }
        edges.push(Sampled {
            points: samples(k, b, e)?,
            taken: taken.contains(&e),
        });
    }
    Ok(Some(Pinches {
        at,
        edges,
        tolerance: FIND * r,
    }))
}

/// The cylinder face that comes to a point at `v` between the two edges, which run straight on
/// into one another there along one plane face, and the edges in the ball's order: first the one
/// of the plane the cylinder starts from along a straight line of its own.
fn pointed_between(
    k: &Kernel,
    b: &mut Brep,
    [e, f]: [EdgeId; 2],
    v: VertexId,
) -> Result<Option<(FaceId, EdgeId, EdgeId)>> {
    let faces = distinct(vertex::faces(b, v)?);
    if faces.len() != 4
        || distinct(vertex::edges(b, v, None)?).len() != 4
        || !runs_straight(k, b, e, f, v)?
    {
        return Ok(None);
    }
    let (on_e, on_f) = (edge::faces(b, e, None)?, edge::faces(b, f, None)?);
    let Some(&c) = faces
        .iter()
        .find(|g| !on_e.contains(g) && !on_f.contains(g))
    else {
        return Ok(None);
    };
    let Some((_, axis, _)) = cylinder(k, b, c)? else {
        return Ok(None);
    };
    for (first, second, on) in [(e, f, &on_e), (f, e, &on_f)] {
        for &g in on {
            let Some(Implicit::Plane { normal, .. }) = exact_implicit_of(k, b, g)? else {
                continue;
            };
            if normal.dot(axis).abs() <= ALIGNED && between(b, v, g, c)?.is_some() {
                return Ok(Some((c, first, second)));
            }
        }
    }
    Ok(None)
}

/// The pinch at `v` between `first` and `second` over the cylinder face `c`, and `second` where
/// the ball stands still on its face.
#[allow(clippy::too_many_lines)] // one closed form, step by step
fn pinch(
    k: &Kernel,
    b: &mut Brep,
    picked: &[EdgeId],
    (first, second): (EdgeId, EdgeId),
    c: FaceId,
    v: VertexId,
    r: f64,
) -> Result<Option<(Pinch, Option<EdgeId>)>> {
    let (on_first, on_second) = (
        distinct(edge::faces(b, first, None)?),
        distinct(edge::faces(b, second, None)?),
    );
    let (&[f0, f1], &[g0, g1]) = (on_first.as_slice(), on_second.as_slice()) else {
        return Ok(None);
    };
    // the plane both edges run along, the face before and the face after
    let (p, before, after) = if f0 == g0 {
        (f0, f1, g1)
    } else if f0 == g1 {
        (f0, f1, g0)
    } else if f1 == g0 {
        (f1, f0, g1)
    } else if f1 == g1 {
        (f1, f0, g0)
    } else {
        return Ok(None);
    };
    let Some(on_p) = plane(k, b, first, p)? else {
        return Ok(None);
    };
    let (Some(line), Some(rim)) = (between(b, v, before, c)?, between(b, v, c, after)?) else {
        return Ok(None);
    };
    if !smooth(k, b, line)? || !smooth(k, b, rim)? {
        return Ok(None);
    }
    let Some((way, reach)) = rolling(k, b, c, line, on_p, r)? else {
        return Ok(None);
    };
    let near = NEAR * (way.rho + r);
    // the cylinder ends on a circle square to its axis
    let level = |q: Vec3| (q - way.o).dot(way.a);
    let ends = [
        point_at(k, b, rim, 0.0)?,
        point_at(k, b, rim, 0.37)?,
        point_at(k, b, rim, 1.0)?,
    ];
    let [Some(q0), Some(q1), Some(q2)] = ends else {
        return Ok(None);
    };
    let at = level(q0);
    if (level(q1) - at).abs() > near || (level(q2) - at).abs() > near {
        return Ok(None);
    }
    let Some(end) = angle_at_level(&way, at, reach) else {
        return Ok(None);
    };
    // the contacts lie where the closed form has them
    if !passes(k, b, line, way.on_c(0.0), near)?
        || !passes(k, b, rim, way.on_c(end), near)?
        || !on_face(k, b, p, way.on_p(0.0), near)?
        || !on_face(k, b, p, way.on_p(end), near)?
        || !on_face(k, b, c, way.on_c(0.5 * end), near)?
    {
        return Ok(None);
    }
    let Some(strip) = way.strip(end) else {
        return Ok(None);
    };
    // a round of the ball's own radius after the cylinder: the ball stands still on it
    let centre = way.centre(end);
    let mut last = None;
    if let Some(Implicit::Torus {
        centre: middle,
        axis,
        major,
        minor,
    }) = exact_implicit_of(k, b, after)?
    {
        if axis.cross(way.a).length() <= ALIGNED && major > way.rho && minor < r + near {
            let off = centre - middle;
            let along = off.dot(axis);
            let radial = (off - axis * along).length();
            if (minor - r).abs() > near || along.abs() > near || (radial - major).abs() > near {
                return Ok(None);
            }
            let Some(next) = next_plane(k, b, picked, second, after, p, v)? else {
                return Ok(None);
            };
            last = Some(next);
        }
    }
    let Some((first_edge, first_to, first_on)) = section(&way, 0.0) else {
        return Ok(None);
    };
    let Some((mid_edge, mid_to, mid_on)) = section(&way, end) else {
        return Ok(None);
    };
    let (n, m0, m1) = (way.n, way.on_p(0.0), way.on_p(end));
    let mut deep = (-n.dot(way.on_c(0.0) - m0)).max(-n.dot(way.on_c(end) - m0));
    let mut standing = None;
    let (last_edge, last_contact, last_to, last_on) = match last {
        None => (mid_edge, way.on_c(end), mid_to, mid_on),
        Some((na, pa)) => {
            if (na.dot(centre - pa) + r).abs() > near {
                return Ok(None);
            }
            let nc = way.out(end) * -1.0;
            let Ok(on) = na.cross(n).unitize() else {
                return Ok(None);
            };
            // onward is away from the cylinder's contact, as the last section turned to the next
            let on = if on.dot(nc) > 0.0 { on * -1.0 } else { on };
            if mid_on.dot(na) <= 0.0 || on.dot(nc) >= 0.0 {
                return Ok(None);
            }
            let Ok(to) = on.cross(n).unitize() else {
                return Ok(None);
            };
            let to = if to.dot(na) < 0.0 { to * -1.0 } else { to };
            let edge = na.dot(pa - m1) / na.dot(to);
            if !(edge.is_finite() && edge > 0.0) {
                return Ok(None);
            }
            deep = deep.max(r - r * na.dot(n));
            // past the corners of the two sections and all of the edge between them
            let mut far = (edge * edge + r * r)
                .sqrt()
                .max((mid_edge * mid_edge + r * r).sqrt());
            for q in samples(k, b, second)? {
                far = far.max((q - centre).length());
            }
            standing = match standing_ball(centre, [n, nc, na], 1.2 * far) {
                Some(s) => Some(s),
                None => return Ok(None),
            };
            (edge, centre + na * r, to, on)
        }
    };
    // the block's outline on the plane, between the two sections
    let Some(axes) = frame(m0, n) else {
        return Ok(None);
    };
    let seen = |q: Vec3| [(q - m0).dot(axes[1]), (q - m0).dot(axes[2])];
    let holds = |q: Vec3| (q - m0).dot(first_on) >= -near && (q - m1).dot(last_on) <= near;
    // a section reaches past the edge and past the ball's other contact, but not to where it
    // would pass the other section
    let past_edge = |edge: f64, contact: Vec3, from: Vec3, to: Vec3, other: Vec3, leaving: Vec3| {
        let far = edge.max((contact - from).dot(to));
        let rate = to.dot(leaving);
        let room = (other - from).dot(leaving) / rate;
        if rate > 0.0 && room.is_finite() {
            (room > far).then(|| far + (0.35 * far).min(0.5 * (room - far)))
        } else {
            Some(1.35 * far)
        }
    };
    let (Some(a0), Some(a1)) = (
        past_edge(first_edge, way.on_c(0.0), m0, first_to, m1, last_on),
        past_edge(last_edge, last_contact, m1, last_to, m0, first_on * -1.0),
    ) else {
        return Ok(None);
    };
    // how far a section reaches in from the contact: room for the round that ends on it
    let inner = if standing.is_some() { 0.5 } else { 1.6 } * r;
    let (start, stop) = (m0 + first_to * a0, m1 - last_to * inner);
    let mut points = vec![start, stop, m1 + last_to * a1];
    let middle = (m0 + m1) * 0.5;
    let corner = vertex::point(b, v)?;
    let mut on_edges = samples(k, b, second)?;
    on_edges.push(corner);
    for q in on_edges {
        if holds(q) {
            let out = q + (q - middle) * 0.1;
            points.push(if holds(out) { out } else { q });
        }
    }
    if !holds(corner) || !points.iter().all(|&q| holds(q)) {
        return Ok(None);
    }
    // the outline is the hull of these points with the first section's inner end put into its side
    // from that section's other end to the last section's inner end: where the ball stands still
    // the two sections lean over one another, and that end lies past the last one. What lies on
    // its side of that line lies in the triangle the three make, or the block would miss it
    let (start, stop) = (seen(start), seen(stop));
    let foot = seen(m0 - first_to * inner);
    let side = |a: [f64; 2], b: [f64; 2], q: [f64; 2]| {
        (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0])
    };
    let sense = side(start, stop, foot).signum();
    let mut kept = vec![start, stop];
    for q in points.into_iter().map(seen) {
        if q == start || q == stop {
            continue;
        }
        if side(start, stop, q) * sense < 0.0 {
            kept.push(q);
        } else if side(stop, foot, q) * sense < 0.0 || side(foot, start, q) * sense < 0.0 {
            return Ok(None);
        }
    }
    let mut outline = hull(kept, 1e-9 * r * r);
    let Some(i) = outline.iter().position(|&q| q == start) else {
        return Ok(None);
    };
    if outline.len() < 3 {
        return Ok(None);
    }
    outline.rotate_left(i);
    if outline.get(1) == Some(&stop) {
        outline.insert(1, foot);
    } else if outline.last() == Some(&stop) {
        outline.push(foot);
    } else {
        return Ok(None);
    }
    let block = Prism {
        frame: axes,
        outline: polygon(&outline),
        levels: [-(deep + r), 0.5 * r],
    };
    let whole = standing.is_some().then_some(second);
    Ok(Some((
        Pinch {
            block,
            strip,
            standing,
        },
        whole,
    )))
}

/// At the angle `q`: how far the section's edge is from the contact on the plane, the direction
/// to it, and the way on.
fn section(way: &Rolling, q: f64) -> Option<(f64, Vec3, Vec3)> {
    Some((way.edge_at(q)?, way.edgeward(q)?, way.onward(q)?))
}

/// The least angle between 0 and `reach` at which the ball's centre is at the level `at` along
/// the axis.
fn angle_at_level(way: &Rolling, at: f64, reach: f64) -> Option<f64> {
    // n . out(q) = want
    let out = way.rho + way.r;
    let want = (way.n.dot(way.p - way.o) - way.r - at * way.n.dot(way.a)) / out;
    let (nx, ny) = (way.n.dot(way.x), way.n.dot(way.y));
    let size = det::hypot(nx, ny);
    if !(size > 0.0 && want.abs() < size) {
        return None;
    }
    let (middle, half) = (det::atan2(ny, nx), det::acos(want / size));
    let turn = std::f64::consts::TAU;
    let mut least: Option<f64> = None;
    for q in [middle - half, middle + half] {
        let q = (q * way.sense).rem_euclid(turn);
        if q > ALIGNED && q <= reach.abs() + ALIGNED && least.is_none_or(|l| q < l) {
            least = Some(q);
        }
    }
    least.map(|q| q * way.sense)
}

fn on_face(k: &Kernel, b: &mut Brep, f: FaceId, p: Point3, tol: f64) -> Result<bool> {
    Ok(crate::query::face::p1::point_on_face(k, b, f, p, tol)?.is_some())
}

/// The plane face the ball meets at the far end of `second` from `v`: the other face there of the
/// picked edge that runs straight on along `p`, into which `after` runs smoothly.
fn next_plane(
    k: &Kernel,
    b: &mut Brep,
    picked: &[EdgeId],
    second: EdgeId,
    after: FaceId,
    p: FaceId,
    v: VertexId,
) -> Result<Option<(Vec3, Point3)>> {
    let Some(w) = end_other_than(b, second, v)? else {
        return Ok(None);
    };
    for e in distinct(vertex::edges(b, w, None)?) {
        if e == second || !picked.contains(&e) || !runs_straight(k, b, second, e, w)? {
            continue;
        }
        let on = distinct(edge::faces(b, e, None)?);
        let (true, Some(&a)) = (on.contains(&p), on.iter().find(|&&f| f != p)) else {
            continue;
        };
        let Some(rim) = between(b, w, after, a)? else {
            continue;
        };
        if smooth(k, b, rim)? {
            return plane(k, b, e, a);
        }
    }
    Ok(None)
}

/// What a ball at `centre` takes off between its contacts in the unit directions `to`, the
/// corner within `half` of the centre.
fn standing_ball(centre: Vec3, to: [Vec3; 3], half: f64) -> Option<Standing> {
    let side = |u: Vec3, v: Vec3, w: Vec3| {
        let n = u.cross(v).unitize().ok()?;
        let inside = n.dot(w);
        if inside.abs() < ALIGNED {
            return None;
        }
        past(centre, if inside > 0.0 { n * -1.0 } else { n }, 4.0 * half)
    };
    let [u, v, w] = to;
    let x = (u + v + w).unitize().ok()? * -1.0;
    let z = any_square_to(x).ok()?;
    Some(Standing {
        centre,
        cube: Prism {
            frame: frame(centre, u)?,
            outline: polygon(&[[-half, -half], [half, -half], [half, half], [-half, half]]),
            levels: [-half, half],
        },
        past_sides: [side(u, v, w)?, side(v, w, u)?, side(w, u, v)?],
        axes: [x, z.cross(x), z],
    })
}

/// What the ball of a convex round of radius `r` takes off past the ends of the picked edges
/// where it rolls on over a concave cylinder, one [`Strip`] an end.
///
/// # Errors
/// The kernel's errors reading and measuring the part.
pub fn runs_on(k: &Kernel, b: &mut Brep, picked: &[EdgeId], r: f64) -> Result<Vec<Strip>> {
    let mut out = Vec::new();
    for &e in picked {
        for v in [edge::start_vertex(b, e)?, edge::end_vertex(b, e)?]
            .into_iter()
            .flatten()
        {
            let at = distinct(vertex::edges(b, v, None)?);
            if at.len() != 4 || at.iter().any(|f| *f != e && picked.contains(f)) {
                continue;
            }
            let faces = distinct(vertex::faces(b, v)?);
            let on = distinct(edge::faces(b, e, None)?);
            let (4, &[s, t]) = (faces.len(), on.as_slice()) else {
                continue;
            };
            for (side, keeps) in [(s, t), (t, s)] {
                if let Some(strip) = run_on(k, b, e, v, (side, keeps), &faces, r)? {
                    out.push(strip);
                }
            }
        }
    }
    Ok(out)
}

/// The strip past the end `v` of the edge `e`, whose face `side` goes on into the cylinder while
/// the ball keeps touching the face `keeps`.
fn run_on(
    k: &Kernel,
    b: &mut Brep,
    e: EdgeId,
    v: VertexId,
    (side, keeps): (FaceId, FaceId),
    faces: &[FaceId],
    r: f64,
) -> Result<Option<Strip>> {
    let mut found = None;
    for &c in faces.iter().filter(|&&f| f != side && f != keeps) {
        if let (Some(line), Some(_)) = (between(b, v, side, c)?, cylinder(k, b, c)?) {
            found = Some((c, line));
        }
    }
    let Some((c, line)) = found else {
        return Ok(None);
    };
    let Some(&end) = faces.iter().find(|f| ![side, keeps, c].contains(f)) else {
        return Ok(None);
    };
    // the end's face meets both others in edges that run straight on from this one: a cusp
    let (Some(at_keeps), Some(at_c)) = (between(b, v, end, keeps)?, between(b, v, end, c)?) else {
        return Ok(None);
    };
    if !runs_straight(k, b, e, at_keeps, v)? || !runs_straight(k, b, e, at_c, v)? {
        return Ok(None);
    }
    let (Some(on_keeps), Some(_)) = (plane(k, b, e, keeps)?, plane(k, b, e, side)?) else {
        return Ok(None);
    };
    if is_concave_edge(k, b, e)? || !smooth(k, b, line)? {
        return Ok(None);
    }
    let Some((way, reach)) = rolling(k, b, c, line, on_keeps, r)? else {
        return Ok(None);
    };
    let near = NEAR * (way.rho + r);
    let corner = vertex::point(b, v)?;
    let (Some(on), Some(middle)) = (way.onward(0.0), point_at(k, b, e, 0.5)?) else {
        return Ok(None);
    };
    // the ball comes to the cylinder all at once, in its section at the edge's end
    if on.cross(corner - middle).length() > ALIGNED * (corner - middle).length()
        || on.dot(corner - middle) <= 0.0
        || (way.on_c(0.0) - corner).dot(on).abs() > near
        || !passes(k, b, line, way.on_c(0.0), near)?
        || !on_face(k, b, keeps, way.on_p(0.0), near)?
    {
        return Ok(None);
    }
    Ok(way.strip(reach))
}

/// Whether each edge between a face of `rolled` and another face of `made` is smooth: the pieces
/// of one ball's way, built apart, are one round.
///
/// # Errors
/// The kernel's errors deciding the edges.
pub fn one_round(k: &Kernel, b: &mut Brep, rolled: &[FaceId], made: &[FaceId]) -> Result<bool> {
    for &f in rolled {
        for e in distinct(face::p4::edges(b, f, None, false, None)?) {
            let on = distinct(edge::faces(b, e, None)?);
            if on.len() == 2 && on.iter().all(|g| made.contains(g)) && !smooth(k, b, e)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
