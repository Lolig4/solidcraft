//! A value edit that leaves freedom moves as little of the drawing as it can.

use cad_values::Vec2;
use solidcraft_geom::prelude::*;

use crate::group::GroupScale;
use crate::{ConstraintKind, CurveKind, Sketch, solve, solve_after_value_edit};

fn v(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

/// A rectangle held square by perpendiculars alone, its sides dimensioned: corners and lines.
fn rectangle(sk: &mut Sketch, at: Vec2, w: f64, h: f64) -> (Vec<usize>, Vec<usize>) {
    let c: Vec<usize> = [v(0.0, 0.0), v(w, 0.0), v(w, h), v(0.0, h)].iter().map(|p| sk.add_point(at + *p, None).unwrap()).collect();
    let l: Vec<usize> = (0..4).map(|i| sk.add_line_pts(c[i], c[(i + 1) % 4], None).unwrap()).collect();
    for i in 0..3 {
        sk.add_constraint(ConstraintKind::Perpendicular { a: l[i], b: l[i + 1] }, None).unwrap();
    }
    (c, l)
}

fn edit(sk: &mut Sketch, id: &str, value: f64) {
    assert!(solve(sk).ok());
    let old = sk.driving_values();
    for c in &mut sk.constraints {
        if c.id == id {
            c.kind.set_value(value);
        }
    }
    let report = solve_after_value_edit(sk, &old);
    assert!(report.ok(), "{report:?}");
}

fn tilted(sk: &Sketch) -> usize {
    sk.curves
        .iter()
        .filter(|c| {
            let CurveKind::Line { a, b } = c.kind else { return false };
            let d = sk.points[b].pos - sk.points[a].pos;
            d.x.abs().min(d.y.abs()) > 1e-6
        })
        .count()
}

/// An outline nothing holds upright, one corner dimensioned from a fixed point, with a slot
/// inside dimensioned from its corner: the dimension moves the whole along, nothing turns.
#[test]
fn a_dimension_to_a_fixed_point_moves_a_loose_outline_along_without_turning_it() {
    let mut sk = Sketch::new();
    let origin = sk.add_point(v(0.0, 0.0), None).unwrap();
    sk.points[origin].fixed = true;
    let (outer, _) = rectangle(&mut sk, v(10.0, 0.0), 60.0, 40.0);
    let (inner, _) = rectangle(&mut sk, v(40.0, 20.0), 8.0, 5.0);
    let reach = sk.add_constraint(ConstraintKind::Distance { p: origin, q: outer[0], value: 10.0 }, None).unwrap();
    for (p, q, value) in [(outer[0], outer[1], 60.0), (outer[1], outer[2], 40.0), (inner[0], inner[1], 8.0), (inner[1], inner[2], 5.0)] {
        sk.add_constraint(ConstraintKind::Distance { p, q, value }, None).unwrap();
    }
    for q in [inner[0], inner[2]] {
        let value = sk.points[outer[0]].pos.dist(sk.points[q].pos);
        sk.add_constraint(ConstraintKind::Distance { p: outer[0], q, value }, None).unwrap();
    }
    let before: Vec<Vec2> = sk.points.iter().map(|p| p.pos).collect();
    edit(&mut sk, &reach, 11.0);
    assert_eq!(tilted(&sk), 0);
    for i in outer.iter().chain(&inner) {
        let (p, was) = (&sk.points[*i], &before[*i]);
        assert!((p.pos - *was).dist(v(1.0, 0.0)) < 1e-6, "{was:?} went to {:?}", p.pos);
    }
}

/// Two rectangles beside each other, nothing between them: a side's dimension changes that side
/// and its opposite, and the other rectangle stays exactly where it is.
#[test]
fn what_a_dimension_does_not_reach_stays_exactly() {
    let mut sk = Sketch::new();
    let (a, _) = rectangle(&mut sk, v(0.0, 0.0), 20.0, 10.0);
    let (b, _) = rectangle(&mut sk, v(30.0, 0.0), 20.0, 10.0);
    let width = sk.add_constraint(ConstraintKind::Distance { p: a[0], q: a[1], value: 20.0 }, None).unwrap();
    let before: Vec<Vec2> = sk.points.iter().map(|p| p.pos).collect();
    edit(&mut sk, &width, 21.0);
    assert_eq!(tilted(&sk), 0);
    for &p in &b {
        assert!(sk.points[p].pos.dist(before[p]) < 1e-7);
    }
    for &p in &a {
        assert!((sk.points[p].pos.y - before[p].y).abs() < 1e-7);
    }
}

/// A chain of walls stepping up and down, held square: making one step longer shifts what comes
/// after it, or what comes before it, along; no wall leans.
#[test]
fn a_longer_step_shifts_the_walls_after_it_without_leaning_them() {
    let mut sk = Sketch::new();
    let at = [v(0.0, 0.0), v(10.0, 0.0), v(10.0, 5.0), v(20.0, 5.0), v(20.0, 0.0), v(30.0, 0.0), v(30.0, 15.0), v(0.0, 15.0)];
    let p: Vec<usize> = at.iter().map(|q| sk.add_point(*q, None).unwrap()).collect();
    sk.points[p[0]].fixed = true;
    let l: Vec<usize> = (0..8).map(|i| sk.add_line_pts(p[i], p[(i + 1) % 8], None).unwrap()).collect();
    for i in 0..7 {
        sk.add_constraint(ConstraintKind::Perpendicular { a: l[i], b: l[i + 1] }, None).unwrap();
    }
    let step = sk.add_constraint(ConstraintKind::Distance { p: p[2], q: p[3], value: 10.0 }, None).unwrap();
    let mut again = sk.clone();
    edit(&mut sk, &step, 12.0);
    assert_eq!(tilted(&sk), 0);
    for (q, was) in p.iter().zip(&at) {
        assert!((sk.points[*q].pos.y - was.y).abs() < 1e-7);
    }
    assert!((sk.points[p[3]].pos.x - sk.points[p[2]].pos.x - 12.0).abs() < 1e-6);
    // The same edit of the same sketch gives the same result to the bit.
    edit(&mut again, &step, 12.0);
    for (a, b) in sk.points.iter().zip(&again.points) {
        assert_eq!(a.pos, b.pos);
    }
}

/// A large change of a side keeps the rectangle the right way round.
#[test]
fn a_large_change_mirrors_nothing() {
    let mut sk = Sketch::new();
    let (a, _) = rectangle(&mut sk, v(0.0, 0.0), 20.0, 10.0);
    let width = sk.add_constraint(ConstraintKind::Distance { p: a[0], q: a[1], value: 20.0 }, None).unwrap();
    edit(&mut sk, &width, 200.0);
    assert_eq!(tilted(&sk), 0);
    let at = |i: usize| sk.points[a[i]].pos;
    assert!(at(1).x > at(0).x && at(3).y > at(0).y);
    assert!((at(0).dist(at(1)) - 200.0).abs() < 1e-6);
}

/// A stored value that differs from its parameter in the last digits, as an imported drawing's
/// does, is no edit: loading solves it by least squares as ever, which gives way at the
/// dimensioned corner, where an edit would move the whole outline along.
#[test]
fn a_difference_in_the_last_digits_is_no_edit() {
    let mut sk = Sketch::new();
    let origin = sk.add_point(v(0.0, 0.0), None).unwrap();
    sk.points[origin].fixed = true;
    let (a, _) = rectangle(&mut sk, v(10.0, 0.0), 60.0, 40.0);
    let reach = sk.add_constraint(ConstraintKind::Distance { p: origin, q: a[0], value: 10.0 }, None).unwrap();
    for (p, q, value) in [(a[0], a[1], 60.0), (a[1], a[2], 40.0)] {
        sk.add_constraint(ConstraintKind::Distance { p, q, value }, None).unwrap();
    }
    let before: Vec<Vec2> = sk.points.iter().map(|p| p.pos).collect();
    edit(&mut sk, &reach, 10.000002);
    assert!(a.iter().any(|&i| sk.points[i].pos.x - before[i].x < 1.5e-6));
}

/// A dimension added with a value of its own is no edit of one the drawing was solved for: it is
/// solved by least squares, each point giving way, so a drawing's steps give the drawing they gave.
#[test]
fn a_dimension_added_with_its_value_is_solved_by_least_squares() {
    let mut sk = Sketch::new();
    let p = [v(41.0, -20.0), v(41.0, 0.0), v(61.0, -20.0)].map(|at| sk.add_point(at, None).unwrap());
    let (wall, arm) = (sk.add_line_pts(p[0], p[1], None).unwrap(), sk.add_line_pts(p[0], p[2], None).unwrap());
    sk.add_constraint(ConstraintKind::Vertical { l: wall }, None).unwrap();
    sk.add_constraint(ConstraintKind::Horizontal { l: arm }, None).unwrap();
    assert!(solve(&mut sk).ok());
    let old = sk.driving_values();
    let reach = sk.add_constraint(ConstraintKind::Distance { p: p[0], q: p[2], value: 21.5 }, None).unwrap();
    assert!(solve_after_value_edit(&mut sk, &old).ok());
    for (i, x) in [(0, 40.5), (1, 40.5), (2, 62.0)] {
        assert!((sk.points[p[i]].pos.x - x).abs() < 1e-6, "{:?}", sk.points[p[i]].pos);
    }
    // The same dimension edited moves its end alone.
    edit(&mut sk, &reach, 23.0);
    for (i, x) in [(0, 40.5), (1, 40.5), (2, 63.5)] {
        assert!((sk.points[p[i]].pos.x - x).abs() < 1e-6, "{:?}", sk.points[p[i]].pos);
    }
}

/// A length inside a group of free scale resizes the whole group; nothing in it turns.
#[test]
fn resizing_a_group_does_not_turn_it() {
    for value in [80.0, 47.0, 25.0] {
        let mut sk = Sketch::new();
        let (_, sides) = rectangle(&mut sk, v(10.0, 5.0), 40.0, 20.0);
        let ids: Vec<String> = sides.iter().map(|l| sk.curves[*l].id.clone()).collect();
        sk.make_group(&ids, GroupScale::Free, None, None).unwrap();
        let length = sk.add_constraint(ConstraintKind::Length { l: sides[0], value: 40.0 }, None).unwrap();
        edit(&mut sk, &length, value);
        for l in 0..sk.curves.len() {
            let CurveKind::Line { a, b } = sk.curves[l].kind else { continue };
            let d = sk.points[b].pos - sk.points[a].pos;
            let turned = d.x.abs().min(d.y.abs()) / d.len();
            assert!(turned < 5e-9, "{value}: line {l} turned by {turned:e}");
        }
    }
}

/// An imported drawing's values differ from their parameters in the last digits, so an edit of one
/// value solves for the others' last digits too. A rectangle that stands on a wall by its
/// coordinates alone, dimensioned along the wall, stays on it as near as that difference, whatever
/// the edited value moves elsewhere.
#[test]
fn what_stands_on_a_wall_by_its_place_alone_stays_on_it_beside_a_value_off_in_the_last_digits() {
    let mut sk = Sketch::new();
    let (wall, _) = rectangle(&mut sk, v(0.0, 0.0), 80.0, 30.0);
    let (on, _) = rectangle(&mut sk, v(60.0, 0.0), 10.0, 5.0);
    let (inside, _) = rectangle(&mut sk, v(10.0, 10.0), 12.0, 8.0);
    let distance = |sk: &mut Sketch, p: usize, q: usize, value: f64| sk.add_constraint(ConstraintKind::Distance { p, q, value }, None).unwrap();
    let height = distance(&mut sk, wall[1], wall[2], 30.0);
    distance(&mut sk, wall[0], wall[1], 80.0);
    distance(&mut sk, on[0], on[1], 10.0);
    distance(&mut sk, on[1], wall[1], 10.0);
    let length = distance(&mut sk, inside[0], inside[1], 12.0);
    distance(&mut sk, inside[1], inside[2], 8.0);
    distance(&mut sk, wall[0], inside[0], 200.0_f64.sqrt());
    assert!(solve(&mut sk).ok());
    let before: Vec<Vec2> = sk.points.iter().map(|p| p.pos).collect();
    let old = sk.driving_values();
    let last_digits = 1.2e-6;
    for c in &mut sk.constraints {
        if c.id == length {
            c.kind.set_value(12.4);
        } else if c.id == height {
            c.kind.set_value(30.0 + last_digits);
        }
    }
    let report = solve_after_value_edit(&mut sk, &old);
    assert!(report.ok(), "{report:?}");
    for &p in &on {
        let off = sk.points[p].pos.y - before[p].y;
        assert!(off.abs() < 0.05 * last_digits, "point {p} moved by {off:e}");
    }
}
