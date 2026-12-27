//! Rounds wider than what bounds them, through ops: a convex round wider than the strip of a
//! boss's cylinder between its edge and the next wall's foot, and a concave round wider than the
//! wall its edge ends at, which turns away into others. Each against its volume in closed form.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test helpers
#![allow(clippy::disallowed_methods)] // the closed forms the tests check against

mod common;
#[path = "../../solidcore/tests/support/solidcraft_fixes.rs"]
mod solidcraft_fixes;

use common::*;
use solidcore_ops::boolean::boolean;
use solidcore_ops::*;

fn union(a: Body, b: Body) -> Body {
    boolean(a, b, BooleanOp::Union).unwrap().unwrap()
}

fn less(a: Body, b: Body) -> Body {
    boolean(a, b, BooleanOp::Subtract).unwrap().unwrap()
}

fn block(from: [f64; 3], to: [f64; 3]) -> Body {
    make_box(from, [to[0] - from[0], to[1] - from[1], to[2] - from[2]]).unwrap()
}

/// The area under the circle of radius `r` about the origin from 0 to `u`.
fn under(r: f64, u: f64) -> f64 {
    0.5 * (u * (r * r - u * u).sqrt() + r * r * (u / r).asin())
}

/// A flat wall `x = 4` that turns at `(4, 3)` into the outside of a cylinder of radius 5 about the
/// origin (3-4-5), and another wall `x = foot` standing on that further round; 4 high, with a
/// ceiling over it from there on or open.
fn boss_beside_a_wall(foot: f64, ceiling: bool) -> Body {
    let boss = less(
        make_cylinder([0.0; 3], 5.0, 4.0).unwrap(),
        block([4.0, -6.0, -1.0], [6.0, 6.0, 5.0]),
    );
    let b = union(boss, block([-10.0, -12.0, 0.0], [4.0, 0.0, 4.0]));
    let b = union(b, block([-10.0, 0.0, 0.0], [foot, 15.0, 4.0]));
    if ceiling {
        union(b, block([-10.0, -12.0, 4.0], [12.0, 15.0, 10.0]))
    } else {
        b
    }
}

/// What the round `r` takes off [`boss_beside_a_wall`]'s section: between the cylinder and the ball
/// from the wall `x = foot` to `x = 4`, the ball `r` from the flat wall and through the foot, or
/// tangent to the cylinder and trimmed at the other wall.
fn taken(foot: f64, r: f64, keep: bool) -> f64 {
    let cx = 4.0 - r;
    let cy = if keep {
        (25.0 - foot * foot).sqrt() - (r * r - (foot - cx).powi(2)).sqrt()
    } else {
        ((5.0 - r).powi(2) - cx * cx).sqrt()
    };
    let ball = under(r, 4.0 - cx) - under(r, foot - cx);
    under(5.0, 4.0) - under(5.0, foot) - cy * (4.0 - foot) - ball
}

fn round(b: &Body, edges: &[usize], r: f64, overflow: EdgeOverflow) -> Result<()> {
    let options = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let each = vec![r; edges.len()];
    blend_with(b, Blend::Round, edges, &each, &[], Corners::Filled, options).map(|_| ())
}

#[test]
fn a_round_wider_than_the_cylinder_beside_it_keeps_the_next_wall_s_foot_or_rolls_past() {
    all_fixes();
    for (foot, r) in [(2.0, 3.5), (2.0, 4.0), (3.0, 2.5)] {
        for (ceiling, overflow) in [
            (false, EdgeOverflow::KeepEdges),
            (true, EdgeOverflow::KeepEdges),
            (false, EdgeOverflow::RollPast),
            (true, EdgeOverflow::RollPast),
        ] {
            let label = format!("foot {foot} r {r} ceiling {ceiling} {overflow:?}");
            let b = boss_beside_a_wall(foot, ceiling);
            let (before, faces) = (volume(&b), b.counts().unwrap()[0]);
            let e = edge_at(&b, [4.0, 3.0, 2.0]);
            round(&b, &[e], r, overflow).unwrap_or_else(|e| panic!("{label}: {e:?}"));
            assert!(b.check(CheckLevel::All).unwrap().is_valid(), "{label}");
            let keep = overflow == EdgeOverflow::KeepEdges;
            let want = before - 4.0 * taken(foot, r, keep);
            let got = volume(&b);
            assert!((got - want).abs() < 1e-9 * want, "{label}: {got} vs {want}");
            // the round in the cylinder's place
            assert_eq!(b.counts().unwrap()[0], faces, "{label}");
        }
    }
}

/// Two such rounds picked together each keep their foot, as each does alone.
#[test]
fn two_rounds_beside_cylinders_each_keep_their_foot() {
    all_fixes();
    let far = boss_beside_a_wall(2.0, false);
    far.transform(&[
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [40.0, 0.0, 0.0, 1.0],
    ])
    .unwrap();
    let b = union(
        union(boss_beside_a_wall(2.0, false), far),
        block([-10.0, -12.0, 4.0], [60.0, 15.0, 8.0]),
    );
    let before = volume(&b);
    let edges = [4.0, 44.0].map(|x| edge_at(&b, [x, 3.0, 2.0]));
    round(&b, &edges, 3.5, EdgeOverflow::KeepEdges).unwrap();
    assert!(b.check(CheckLevel::All).unwrap().is_valid());
    let want = before - 8.0 * taken(2.0, 3.5, true);
    assert!((volume(&b) - want).abs() < 1e-9 * want);
}

/// A pin on the strip of cylinder the round would take: nothing says what becomes of it.
#[test]
fn a_round_does_not_take_a_cylinder_something_stands_on() {
    all_fixes();
    let b = union(
        boss_beside_a_wall(2.0, false),
        block([2.8, 3.0, 1.0], [3.2, 6.0, 2.0]),
    );
    let before = volume(&b);
    let e = edge_at(&b, [4.0, 3.0, 2.0]);
    assert!(round(&b, &[e], 3.5, EdgeOverflow::KeepEdges).is_err());
    assert!((volume(&b) - before).abs() < 1e-9);
}

/// Under a ceiling at z = 6, a wall `y = 0` from x = 0, where the ceiling goes on over the open, to
/// x = 10, where it runs into the side of a post. The post stands out `steps[0]` from the wall, and
/// beside it each wall 2 further back stands out further, the last past everything.
fn corner_beside_posts(steps: &[f64]) -> Body {
    let mut b = union(
        block([-10.0, -8.0, 6.0], [30.0, 20.0, 12.0]),
        block([0.0, -8.0, 0.0], [30.0, 0.0, 6.0]),
    );
    let mut from = 0.0;
    for (i, &to) in steps.iter().chain(&[20.0]).enumerate() {
        let x = 10.0 + 2.0 * i as f64;
        b = union(b, block([x, from, 0.0], [30.0, to, 6.0]));
        from = to;
    }
    b
}

/// The section of the fill of a round `r` further than `y` from the wall.
fn fill_past(r: f64, y: f64) -> f64 {
    r * (r - y) - under(r, r - y)
}

#[test]
fn a_concave_round_wider_than_the_post_it_ends_at_runs_on_to_the_next_wall() {
    all_fixes();
    for (steps, r) in [
        (vec![3.0], 4.0),
        (vec![0.5], 4.0),
        (vec![1.0, 2.5], 4.0),
        (vec![3.0], 3.2),
        // past the post by a hair: the strip left on the next wall is thinner than any face
        (vec![3.997], 4.0),
        (vec![1.0, 3.997], 4.0),
        (vec![3.0], 5.5),
    ] {
        let label = format!("steps {steps:?} r {r}");
        let b = corner_beside_posts(&steps);
        let (before, faces) = (volume(&b), b.counts().unwrap()[0]);
        let e = edge_at(&b, [5.0, 0.0, 6.0]);
        round(&b, &[e], r, EdgeOverflow::KeepEdges).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        assert!(b.check(CheckLevel::All).unwrap().is_valid(), "{label}");
        let past: f64 = steps.iter().map(|&y| 2.0 * fill_past(r, y)).sum();
        let want = before + 10.0 * fill_past(r, 0.0) + past;
        let got = volume(&b);
        assert!((got - want).abs() < 1e-9 * want, "{label}: {got} vs {want}");
        assert_eq!(b.counts().unwrap()[0], faces + 1, "{label}");
    }
}

/// What the fill would meet besides the walls: a bore in the wall that closes it, a dent in the
/// post's side, a gap in place of the second wall, a post that stops short of the round's foot. A
/// refusal that leaves the body as it was, never a fill into them.
#[test]
fn a_concave_round_past_a_post_does_not_fill_what_the_walls_leave_open() {
    all_fixes();
    let sharp = || corner_beside_posts(&[3.0]);
    let cases = [
        (
            "bore",
            less(sharp(), block([11.5, 3.05, 5.0], [16.0, 3.4, 5.95])),
        ),
        (
            "dent",
            less(sharp(), block([9.5, 0.5, 5.0], [10.3, 1.0, 5.5])),
        ),
        (
            "gap",
            less(sharp(), block([12.0, 3.0, -1.0], [31.0, 21.0, 6.0])),
        ),
        (
            "short post",
            less(sharp(), block([10.0, 1.0, -1.0], [12.0, 3.0, 5.0])),
        ),
    ];
    for (what, b) in cases {
        let before = volume(&b);
        let e = edge_at(&b, [5.0, 0.0, 6.0]);
        assert!(
            round(&b, &[e], 4.0, EdgeOverflow::KeepEdges).is_err(),
            "{what}"
        );
        assert!((volume(&b) - before).abs() < 1e-9, "{what}");
    }
}
