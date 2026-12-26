//! A value edit that leaves freedom is solved to the state that changes the least *sparsely*.
//!
//! LM takes the shortest (least squares) step, which spreads a change over everything the
//! constraints leave free: an outline held square only by perpendiculars turns a little so that
//! many points move a little. Other CAD programs keep the drawing: whole blocks move along
//! unturned, the change stays in the lines that have to change, and what need not move stays.
//! That is the minimum of
//!
//! `Σ_lines |Δ(end − start)| + POINT_WEIGHT · Σ_points |Δposition|`
//!
//! subject to the constraints: sums of lengths, not of their squares, so that a few large
//! changes beat many small ones. It is found from the stored state by iteratively reweighted
//! least squares; what did not move is then put back exactly and LM settles the rest.
//!
//! A dimension added to the drawing with a value of its own is no such edit: LM solves for it.

use super::*;

/// What moving a point costs against changing a line by the same amount.
const POINT_WEIGHT: f64 = 0.1;
/// The reweighted steps at most.
const MAX_STEPS: usize = 200;
/// The constraints' weight against the change's: its inverse.
const PENALTY: f64 = 1e-8;
/// Damping of each step, against weights of about one.
const DAMPING: f64 = 1e-2;
/// The smoothing of the lengths ends at this share of the edit.
const SMOOTHING: f64 = 1e-3;
/// The steps settled when the last one moved nothing by more than this share of the edit. Stopped
/// earlier, a group that changes its size is left turned a little.
const SETTLED: f64 = 1e-6;
/// A point that moved less than this share of the edit did not move.
const STILL: f64 = 3e-2;
/// A driving value that changed by less than this (mm or radians) was not edited: every load
/// solves the sketch against its stored values, and an imported drawing's differ from their
/// parameters in the last digits.
pub(super) const EDITED: f64 = 1e-4;

/// Two points (`None`: a constant of this solve) whose offset from one another should stay.
struct Edge {
    a: Option<usize>,
    b: Option<usize>,
    weight: f64,
}

impl Edge {
    fn change(&self, x: &[f64], x0: &[f64]) -> Vec2 {
        let of = |v: Option<usize>| v.map_or(Vec2::new(0.0, 0.0), |v| moved(x, x0, v));
        of(self.b) - of(self.a)
    }
}

fn moved(x: &[f64], x0: &[f64], v: usize) -> Vec2 {
    let d = |k: usize| x.get(k).copied().unwrap_or(0.0) - x0.get(k).copied().unwrap_or(0.0);
    Vec2::new(d(v), d(v + 1))
}

/// The offsets that make up the drawing's shape, among the points of one component.
fn edges(sk: &Sketch, lay: &Layout, blocks: &[(Block, Vec<usize>)], col: &[usize]) -> Vec<Edge> {
    let n = col.len();
    // A point's variable; `Some(None)` a constant; `None` a variable of another solve.
    let end = |p: usize| match lay.pvar.get(p).copied().flatten() {
        Some(v) => (col.get(v).copied().unwrap_or(usize::MAX) < n).then_some(Some(v)),
        None => Some(None),
    };
    let mut out = Vec::new();
    let mut add = |p: usize, q: usize, weight: f64| {
        if let (Some(a), Some(b)) = (end(p), end(q))
            && (a.is_some() || b.is_some())
        {
            out.push(Edge { a, b, weight });
        }
    };
    for curve in &sk.curves {
        match &curve.kind {
            CurveKind::Line { a, b } => add(*a, *b, 1.0),
            CurveKind::Arc { c, a, b } => {
                add(*c, *a, 0.5);
                add(*c, *b, 0.5);
            }
            kind => {
                let points = kind.point_ids();
                for pair in points.windows(2) {
                    if let [p, q] = pair {
                        add(*p, *q, 0.5);
                    }
                }
            }
        }
    }
    // A point held on a line goes along with it.
    for (block, _) in blocks {
        let Block::User(_, kind) = block else { continue };
        let (p, c) = match **kind {
            ConstraintKind::PointOnCurve { p, c } => (p, c),
            ConstraintKind::Midpoint { p, l } => (p, l),
            _ => continue,
        };
        if let Some(CurveKind::Line { a, b }) = sk.curves.get(c).map(|c| &c.kind) {
            add(p, *a, 0.5);
            add(p, *b, 0.5);
        }
    }
    out
}

/// What the state `x` changes of the stored one `x0`.
fn cost(lay: &Layout, edges: &[Edge], vars: &[usize], x: &[f64], x0: &[f64]) -> f64 {
    let shape: f64 = edges.iter().map(|e| e.weight * e.change(x, x0).len()).sum();
    let places: f64 = vars
        .iter()
        .map(|&v| {
            if !lay.is_point(v) {
                (x.get(v).copied().unwrap_or(0.0) - x0.get(v).copied().unwrap_or(0.0)).abs()
            } else if v & 1 == 0 {
                POINT_WEIGHT * moved(x, x0, v).len()
            } else {
                0.0
            }
        })
        .sum();
    shape + places
}

/// The reweighted steps from `x0` towards the constraints of `blocks`; `None` when they do not
/// arrive.
fn descend(
    sk: &Sketch,
    lay: &Layout,
    blocks: &[(Block, Vec<usize>)],
    vars: &[usize],
    x0: &[f64],
    col: &[usize],
    edges: &[Edge],
    size: f64,
) -> Option<(usize, Vec<f64>)> {
    let n = vars.len();
    let column = |v: usize| col.get(v).copied().filter(|c| *c < n);
    let pairs: Vec<Vec<usize>> =
        edges.iter().flat_map(|e| [0, 1].map(|k| [e.a, e.b].into_iter().flatten().filter_map(|v| column(v + k)).collect())).collect();
    let mut system_of = SparseSystem::with_groups(blocks, col, n, &pairs);
    let mut x = x0.to_vec();
    let mut smoothing = size;
    for it in 0..MAX_STEPS {
        if cancelled() {
            return None;
        }
        let (r, _, _) = system(sk, lay, blocks, &mut x, false);
        let mut g = vec![0.0; n];
        if !system_of.fill(sk, lay, blocks, &mut x, &r, &mut g) {
            return None;
        }
        let SparseSystem { pattern, normal, slots, .. } = &mut system_of;
        for v in &mut normal.vals {
            *v /= PENALTY;
        }
        let mut rhs: Vec<f64> = g.iter().map(|g| -g / PENALTY).collect();
        // `weight / 2 · (Σ sᵢ δᵢ + now)²`, the sum over the given columns and signs.
        let mut pull = |terms: &[(Option<usize>, f64)], weight: f64, now: f64| {
            for &(i, si) in terms {
                let Some(i) = i else { continue };
                if let Some(b) = rhs.get_mut(i) {
                    *b -= weight * now * si;
                }
                for &(k, sk) in terms {
                    if let Some(slot) = k.and_then(|k| normal.slot(i, k))
                        && let Some(a) = normal.vals.get_mut(slot)
                    {
                        *a += weight * si * sk;
                    }
                }
            }
        };
        let weigh = |length: f64| size / length.max(smoothing);
        for e in edges {
            let change = e.change(&x, x0);
            let w = e.weight * weigh(change.len());
            for (k, now) in [change.x, change.y].into_iter().enumerate() {
                pull(&[(e.a.and_then(|v| column(v + k)), -1.0), (e.b.and_then(|v| column(v + k)), 1.0)], w, now);
            }
        }
        for &v in vars {
            if !lay.is_point(v) {
                let now = x.get(v).copied().unwrap_or(0.0) - x0.get(v).copied().unwrap_or(0.0);
                pull(&[(column(v), 1.0)], weigh(now.abs()), now);
            } else if v & 1 == 0 {
                let d = moved(&x, x0, v);
                let heavy = if lay.heavy.get(v).copied().unwrap_or(false) { MIRROR_AXIS_WEIGHT } else { 1.0 };
                let w = POINT_WEIGHT * heavy * weigh(d.len());
                pull(&[(column(v), 1.0)], w, d.x);
                pull(&[(column(v + 1), 1.0)], w, d.y);
            }
        }
        let shift = vec![DAMPING; n];
        let step = pattern.solve_bound(normal, slots, &shift, &rhs, &cancelled)?;
        let mut largest = 0.0_f64;
        for &v in vars {
            if let (Some(d), Some(slot)) = (column(v).and_then(|c| step.get(c)), x.get_mut(v)) {
                *slot += d;
                largest = largest.max(d.abs());
            }
        }
        if smoothing <= SMOOTHING * size && largest < SETTLED * size && max_abs(&r) < 1e-3 * size {
            return Some((it + 1, x));
        }
        smoothing = (smoothing * 0.85).max(SMOOTHING * size);
    }
    // Not settled: still a start for LM when the constraints nearly hold.
    (max_abs(&system(sk, lay, blocks, &mut x, false).0) < 1e-2 * size).then_some((MAX_STEPS, x))
}

/// The state `x` with the noise of the reweighted steps taken out: the points joined by lines
/// that did not change move by one and the same offset, and a coordinate that did not move is
/// where `x0` has it. Returns the variables put back exactly.
fn snap(lay: &Layout, edges: &[Edge], vars: &[usize], x: &mut [f64], x0: &[f64], still: f64) -> Vec<usize> {
    let points = lay.points / 2;
    // One group more than the points: the constants.
    let mut parent: Vec<usize> = (0..=points).collect();
    let group = |v: Option<usize>| v.map_or(points, |v| v / 2);
    for e in edges {
        if e.change(x, x0).len() < still {
            union(&mut parent, group(e.a), group(e.b));
        }
    }
    let mut sum = vec![(Vec2::new(0.0, 0.0), 0.0_f64); points + 1];
    for &v in vars.iter().filter(|&&v| lay.is_point(v) && v & 1 == 0) {
        let g = find(&mut parent, v / 2);
        if let Some((s, count)) = sum.get_mut(g) {
            *s += moved(x, x0, v);
            *count += 1.0;
        }
    }
    // Groups that moved alike without a line between them moved by one offset too: the larger
    // group's, and none where they stayed.
    let ground = find(&mut parent, points);
    let mut groups: Vec<usize> = (0..points).filter(|&g| sum.get(g).is_some_and(|s| s.1 > 0.0)).collect();
    groups.sort_by(|&a, &b| sum.get(b).map_or(0.0, |s| s.1).total_cmp(&sum.get(a).map_or(0.0, |s| s.1)).then(a.cmp(&b)));
    let mut offsets = vec![Vec2::new(0.0, 0.0)];
    let mut offset = vec![Vec2::new(0.0, 0.0); points + 1];
    for g in groups {
        let Some(&(s, count)) = sum.get(g) else { continue };
        if g == ground {
            continue;
        }
        let mean = s * (1.0 / count);
        let by = offsets.iter().copied().find(|o: &Vec2| o.dist(mean) < still).unwrap_or_else(|| {
            offsets.push(mean);
            mean
        });
        if let Some(slot) = offset.get_mut(g) {
            *slot = by;
        }
    }
    let mut pin = Vec::new();
    for &v in vars {
        let Some(s0) = x0.get(v).copied() else { continue };
        let now = x.get(v).copied().unwrap_or(s0);
        let by = if lay.is_point(v) {
            let g = find(&mut parent, v / 2);
            offset.get(g).map_or(0.0, |o| if v & 1 == 0 { o.x } else { o.y })
        } else {
            now - s0
        };
        let by = if by.abs() < still { 0.0 } else { by };
        if let Some(slot) = x.get_mut(v) {
            *slot = s0 + by;
        }
        if by == 0.0 {
            pin.push(v);
        }
    }
    pin
}

/// How much `after` changes the drawing of `before` (the same entities): what [`keep_drawing`]
/// makes least.
pub(super) fn change_between(before: &Sketch, after: &Sketch) -> f64 {
    let lay = layout(before, &Hold::default());
    let (x0, x) = (initial_x(before, &lay), initial_x(after, &layout(after, &Hold::default())));
    let (blocks, _) = build_blocks(before, &lay, &points_on_curves(before));
    let vars: Vec<usize> = (0..lay.n).collect();
    cost(&lay, &edges(before, &lay, &blocks, &vars), &vars, &x, &x0)
}

/// Solve the component again for the edited values as locally as the constraints allow, and
/// put that into `x` in place of the least squares solution there when it solves, turns nothing
/// over that that one keeps, and changes less of the drawing. A component the constraints
/// determine is left alone. Returns the iterations and the residual of the new solution.
pub(super) fn keep_drawing(
    sk: &Sketch,
    lay: &Layout,
    blocks: &[(Block, Vec<usize>)],
    vars: &[usize],
    x: &mut [f64],
    x0: &[f64],
    col: &mut [usize],
    edit: &ValueEdit,
    residual: f64,
    budget: &mut Budget,
) -> (usize, Option<f64>) {
    if !edit.edited {
        return (0, None);
    }
    // Mirrored lines keep their lengths, not their vectors (`keep_symmetry_lengths`).
    if blocks.iter().any(|(b, _)| matches!(b, Block::User(_, ConstraintKind::SymmetricLines { .. }))) {
        return (0, None);
    }
    let n = vars.len();
    columns(col, vars, vars);
    let mut start = x0.to_vec();
    let size = max_abs(&system(sk, lay, blocks, &mut start, false).0);
    if !(size > ACCEPT && size.is_finite()) || !edit.starts_solved(&State { sk, lay, x: x0 }, blocks) {
        return (0, None);
    }
    let jacobian = local_system(sk, lay, blocks, &mut start, col, n).1;
    if Reduced::of(&jacobian, 1e-7).determined().1 >= n {
        return (0, None);
    }
    let edges = edges(sk, lay, blocks, col);
    let Some((mut its, found)) = descend(sk, lay, blocks, vars, x0, col, &edges, size) else { return (0, None) };
    // What barely changed did not: put it back exactly, and LM settles the rest.
    let mut settled = found.clone();
    let pin = snap(lay, &edges, vars, &mut settled, x0, STILL * size);
    let rest: Vec<usize> = vars.iter().copied().filter(|v| !pin.contains(v)).collect();
    let reading = blocks_reading(blocks, &rest);
    columns(col, &rest, vars);
    let mut r = max_abs(&system(sk, lay, blocks, &mut settled, false).0);
    if r >= TOL && !rest.is_empty() {
        let (more, _) = lm_in(sk, lay, &reading, &rest, &mut settled, col, budget, false);
        its += more;
        r = max_abs(&system(sk, lay, blocks, &mut settled, false).0);
    }
    columns(col, vars, vars);
    // What was put back may have to move after all, by a hair: an imported drawing's other values
    // differ from their parameters in the last digits, and these are solved for too. From there
    // nothing moves by more than about that difference; the reweighted steps' own state has their
    // noise on every point, also on those nothing holds.
    if !(r < ACCEPT) {
        let (more, got) = lm_in(sk, lay, blocks, vars, &mut settled, col, budget, false);
        its += more;
        r = got;
    }
    if !(r < ACCEPT) {
        settled = found;
        let (more, got) = lm_in(sk, lay, blocks, vars, &mut settled, col, budget, false);
        its += more;
        r = got;
    }
    if !(r < ACCEPT) {
        return (its, None);
    }
    r = r.min(polish(sk, lay, blocks, vars, &mut settled, col, r, budget));
    let today = residual < ACCEPT;
    let now = State { sk, lay, x: &settled };
    let was = State { sk, lay, x: x0 };
    let old = State { sk, lay, x };
    let kept: Vec<usize> = edit.flipped(&old).copied().collect();
    let turns_over = edit.flipped(&now).any(|c| !today || !kept.contains(c));
    // No line turns end for end, or shrinks away.
    let lost = sk.curves.iter().enumerate().any(|(l, c)| {
        if !matches!(c.kind, CurveKind::Line { .. }) {
            return false;
        }
        let dir = |s: &State| {
            let (a, b) = s.line(l);
            b - a
        };
        let (d0, d1, d) = (dir(&was), dir(&now), dir(&old));
        let bad = |d1: Vec2| d0.dot(d1) < 0.0 || d1.len() < 1e-2 * d0.len();
        bad(d1) && !(today && bad(d))
    });
    let dearer = today && kept.is_empty() && cost(lay, &edges, vars, &settled, x0) > cost(lay, &edges, vars, x, x0) * (1.0 + 1e-9);
    if turns_over || lost || dearer {
        return (its, None);
    }
    for &v in vars {
        if let (Some(s), Some(new)) = (x.get_mut(v), settled.get(v)) {
            *s = *new;
        }
    }
    (its, Some(r))
}
