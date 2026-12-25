//! Rounds whose ball rolls on over an earlier round's cylinder where the edge it rounds does not
//! run along it: a wall's upright edge rounded after its foot was, down to a slanting cut that
//! passes the edge's end, and the slanting cut's own edges rounded after that, where the foot's
//! round comes to a point between two of them.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test helpers
#![allow(clippy::disallowed_methods)] // the closed forms the tests check against

mod common;

use solidcore::curve::curve::Curve;
use solidcore::primitive::api_curves::create_line_segment;
use solidcore::query::api_queries::closest_to_points;
use solidcore::sweep::api_brep::create_taper_extrude;
use solidcore::Vec3;

use common::*;
use solidcore_ops::boolean::boolean;
use solidcore_ops::*;

/// A block `long` by 9 by `floor` high with a wall on it from y = `wall` on, its foot rounded by
/// `foot`; its end at x = `long` is cut from the wall's upright edge down to the front, `slant`
/// of x for each y, starting `off` past the wall. Mirrored, x runs the other way.
#[derive(Clone, Copy, Debug)]
struct Part {
    long: f64,
    floor: f64,
    wall: f64,
    foot: f64,
    slant: f64,
    off: f64,
    mirrored: bool,
}

const PART: Part = Part {
    long: 14.0,
    floor: 5.0,
    wall: 5.5,
    foot: 0.9,
    slant: 1.0,
    off: 0.0,
    mirrored: false,
};

impl Part {
    fn at(self, p: [f64; 3]) -> [f64; 3] {
        [if self.mirrored { -p[0] } else { p[0] }, p[1], p[2]]
    }

    fn block(self, from: [f64; 3], size: [f64; 3]) -> Body {
        let low = if self.mirrored {
            [-from[0] - size[0], from[1], from[2]]
        } else {
            from
        };
        make_box(low, size).unwrap()
    }

    /// The part before the cut.
    fn whole(self) -> Body {
        let b = boolean(
            self.block([0.0; 3], [self.long, 9.0, self.floor]),
            self.block(
                [0.0, self.wall, self.floor],
                [self.long, 9.0 - self.wall, 4.0],
            ),
            BooleanOp::Union,
        )
        .unwrap()
        .unwrap();
        round(&b, &[self.at([6.0, self.wall, self.floor])], self.foot).unwrap();
        b
    }

    /// The point of the slanting plane at `y` and `z`.
    fn on_cut(self, y: f64, z: f64) -> [f64; 3] {
        self.at([self.long - self.slant * (self.wall + self.off - y), y, z])
    }

    fn cut(self, b: Body) -> Body {
        let (l, w) = (self.long, self.wall + self.off);
        let mut pts = vec![
            self.on_cut(0.0, -1.0),
            self.at([l + 1.0, 0.0, -1.0]),
            self.at([l + 1.0, w, -1.0]),
            self.at([l, w, -1.0]),
        ];
        if self.mirrored {
            pts.reverse();
        }
        let tool = built(move |k| {
            let mut curves = Vec::new();
            for i in 0..pts.len() {
                let (a, c) = (pts[i], pts[(i + 1) % pts.len()]);
                curves.push(Curve::from(create_line_segment(
                    Vec3::new(a[0], a[1], a[2]),
                    Vec3::new(c[0], c[1], c[2]),
                )?));
            }
            let refs: Vec<Option<&Curve>> = curves.iter().map(Some).collect();
            create_taper_extrude(k, &refs, 14.0, 0.0, 3, false)
        });
        boolean(b, tool, BooleanOp::Subtract).unwrap().unwrap()
    }

    /// The wall's upright edge above the foot's round.
    fn upright(self) -> [f64; 3] {
        self.at([self.long, self.wall, self.floor + 2.5])
    }

    /// The part with the wall's end and foot rounded by `first` before the cut: the round of the
    /// upright edge as it is meant to come out after it.
    fn rounded_first(self, first: f64) -> Body {
        let b = self.whole();
        let s = self.foot * std::f64::consts::FRAC_1_SQRT_2;
        let on_foot = self.at([
            self.long,
            self.wall - self.foot + s,
            self.floor + self.foot - s,
        ]);
        round(&b, &[self.upright(), on_foot], first).unwrap();
        self.cut(b)
    }

    /// The slanting plane's edges on `b` ([`Part::rounded_first`]): along the floor, along the
    /// first round, and the upright one below it.
    fn along_cut(self, b: &Body, first: f64) -> [usize; 3] {
        // a point of the first round's edge: over the axis's section where the round's own
        // section, a circle, meets the plane
        let (k, brep) = kernel_copy(b);
        let guess = self.on_cut(self.wall - 0.3 * first, self.floor - 0.15 * first);
        let q = Vec3::new(guess[0], guess[1], guess[2]);
        let near = brep
            .edge_list()
            .iter()
            .map(|&e| {
                solidcore::query::api_queries::edge_closest_point(&k, &brep, e, q)
                    .unwrap()
                    .closest
                    .distance
            })
            .enumerate()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
            .0;
        [
            edge_at(b, self.on_cut(1.0, self.floor)),
            near,
            edge_at(b, self.on_cut(self.wall, 1.0)),
        ]
    }
}

fn round(b: &Body, at: &[[f64; 3]], r: f64) -> Result<Blended> {
    let edges: Vec<usize> = at.iter().map(|&p| edge_at(b, p)).collect();
    blend(b, Blend::Round, &edges, &[r], &[], Corners::Filled)
}

fn faces(b: &Body) -> usize {
    kernel_copy(b).1.face_list().len()
}

/// The upright edge rounded after the cut is the round made before it, cut: the ball rolls on
/// from the wall over the foot's round until the slanting cut has cut it off. The cut's plane
/// holds the edge, so its corner there is a cusp.
#[test]
fn a_round_rolls_on_over_the_foot_round_past_its_edges_end() {
    all_fixes();
    for (foot, first, slant) in [
        (0.9, 0.9, 1.0),
        (0.9, 0.5, 1.0),
        (1.2, 0.7, 1.4),
        (1.2, 0.4, 0.8),
    ] {
        for mirrored in [false, true] {
            let part = Part {
                foot,
                slant,
                mirrored,
                ..PART
            };
            let what = format!("{part:?} first {first}");
            let b = part.cut(part.whole());
            let sharp = volume(&b);
            let made =
                round(&b, &[part.upright()], first).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert!(b.check(CheckLevel::All).unwrap().is_valid(), "{what}");
            let want = part.rounded_first(first);
            let (got, wanted) = (sharp - volume(&b), sharp - volume(&want));
            assert!(
                (got - wanted).abs() < 1e-6,
                "{what}: took {got}, not {wanted}"
            );
            assert_eq!(faces(&b), faces(&want), "{what}");
            assert_eq!(
                made.made.len(),
                2,
                "{what}: the round and the ball's way on"
            );
        }
    }
}

/// A ball wider than the foot's round leaves it for the floor before the cut has cut it off:
/// that way on is not planned, and the round ends square as it always did.
#[test]
fn a_round_that_would_roll_on_to_the_floor_ends_square() {
    all_fixes();
    let b = PART.cut(PART.whole());
    let sharp = volume(&b);
    let first = 1.4;
    round(&b, &[PART.upright()], first).unwrap();
    assert!(b.check(CheckLevel::All).unwrap().is_valid());
    // the wall is 4 high, its foot's round starts 0.9 above the floor
    let square = (1.0 - std::f64::consts::FRAC_PI_4) * first * first * (4.0 - PART.foot);
    let took = sharp - volume(&b);
    assert!((took - square).abs() < 1e-6, "{took} vs {square}");
}

/// Every point of the round's faces is where a ball of the radius touches it from within that
/// lies in the part as it was: the round is the ball's, on every piece of its way. Asked from
/// points inside the result whose nearest boundary point is on one of the round's faces, so the
/// line on through them is square to the face there. `turn` is how far the part's own edges turn
/// where they should run on straight: the ball's centre is not told closer than that.
fn is_the_balls(
    before: &Body,
    after: &Body,
    made: &[usize],
    (r, turn): (f64, f64),
    corner: [f64; 3],
    what: &str,
) {
    let (mut k, mut was) = kernel_copy(before);
    let (mut l, mut now) = kernel_copy(after);
    let round: Vec<_> = made.iter().map(|&i| now.face_list()[i]).collect();
    let (all_was, all_now) = (was.face_list().to_vec(), now.face_list().to_vec());
    let steps = 9;
    let mut grid = Vec::new();
    for i in 0..steps {
        for j in 0..steps {
            for h in 0..steps {
                let at = |n: i32| (f64::from(n) / f64::from(steps - 1) - 0.5) * 4.0;
                grid.push([
                    corner[0] + at(i) * r,
                    corner[1] + at(j) * r,
                    corner[2] + at(h) * r,
                ]);
            }
        }
    }
    let inside: Vec<Vec3> = grid
        .iter()
        .zip(after.classify_points(&grid).unwrap())
        .filter(|(_, c)| matches!(c, Ok(PointClass::Inside)))
        .map(|(p, _)| Vec3::new(p[0], p[1], p[2]))
        .collect();
    let id = solidcore::topology::BrepId::from_index(0);
    let near_all = closest_to_points(&mut l, &mut now, id, &all_now, &inside).unwrap();
    let near_round = closest_to_points(&mut l, &mut now, id, &round, &inside).unwrap();
    let mut centres = Vec::new();
    for ((p, a), m) in inside.iter().zip(near_all).zip(near_round) {
        let (a, m) = (a.unwrap(), m.unwrap());
        if m.distance <= a.distance + 1e-9 && m.distance > 0.02 * r && m.distance < 0.9 * r {
            let q = m.on_members;
            centres.push(q + (*p - q) * (r / m.distance));
        }
    }
    assert!(centres.len() > 12, "{what}: {} samples", centres.len());
    let gaps = closest_to_points(&mut k, &mut was, id, &all_was, &centres).unwrap();
    for (c, gap) in centres.iter().zip(gaps) {
        let d = gap.unwrap().distance;
        assert!(
            (d - r).abs() < 2e-5 * r.max(1.0) + turn * r,
            "{what}: ball at {c:?} is {d} off"
        );
    }
}

/// The slanting cut's edges along the floor, along the first round and up the corner, rounded in
/// one: between the first two the foot's round comes to a point, and the ball rolls over it. With
/// the first round's own radius it then stands still on that round. Picked in every order, on
/// either side, and with the cut a hair off the wall's edge, within the tolerance: the edges then
/// meet at the point at an angle that goes with the root of that hair.
#[test]
fn a_round_rolls_over_a_foot_round_that_comes_to_a_point_between_its_edges() {
    all_fixes();
    for (foot, first, slant, r, mirrored, off, order) in [
        (0.9, 0.9, 1.0, 0.45, false, 0.0, [0, 1, 2]),
        (0.9, 0.9, 1.0, 0.9, true, 0.0, [2, 0, 1]),
        (0.9, 0.9, 1.0, 0.1, true, 0.0, [1, 2, 0]),
        (1.2, 1.2, 1.0, 1.2, false, 0.0, [2, 1, 0]),
        (1.2, 0.9, 0.75, 0.5, true, 0.0, [0, 2, 1]),
        (1.2, 0.9, 0.75, 0.9, false, 0.0, [1, 0, 2]),
        (0.7, 0.7, 1.0, 0.7, false, 2e-8, [0, 1, 2]),
        (0.7, 0.7, 1.0, 0.7, true, -2e-8, [0, 1, 2]),
        (0.9, 0.9, 1.0, 0.45, false, -2e-8, [2, 1, 0]),
    ] {
        let part = Part {
            foot,
            slant,
            off,
            mirrored,
            ..PART
        };
        let what = format!("{part:?} first {first} r {r} {order:?}");
        let b = part.rounded_first(first);
        let before = b.copy().unwrap();
        let picks = part.along_cut(&b, first);
        let edges: Vec<usize> = order.iter().map(|&i| picks[i]).collect();
        let made = blend(&b, Blend::Round, &edges, &[r], &[], Corners::Filled)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!(b.check(CheckLevel::All).unwrap().is_valid(), "{what}");
        assert_eq!(b.solid_count().unwrap(), 1, "{what}");
        assert_eq!(made.made.len(), 4, "{what}");
        assert_eq!(faces(&b), faces(&before) + 4, "{what}");
        let corner = part.on_cut(part.wall - foot, part.floor);
        let after = volume(&b);
        let turn = (2.0 * part.off.abs() / foot).sqrt();
        is_the_balls(&before, &b, &made.made, (r, turn), corner, &what);
        if off != 0.0 {
            // it takes off what it does where the cut meets the wall's edge exactly
            let b = Part { off: 0.0, ..part }.rounded_first(first);
            let sharp = volume(&b);
            let picks = part.along_cut(&b, first);
            let edges: Vec<usize> = order.iter().map(|&i| picks[i]).collect();
            blend(&b, Blend::Round, &edges, &[r], &[], Corners::Filled).unwrap();
            let (got, wanted) = (volume(&before) - after, sharp - volume(&b));
            assert!(
                (got - wanted).abs() < 1e-5,
                "{what}: took {got}, not {wanted}"
            );
        }
    }
}

/// A ball wider than the first round cannot follow it: refused, the part as it was.
#[test]
fn a_round_wider_than_the_round_after_the_point_is_refused() {
    all_fixes();
    let b = PART.rounded_first(0.9);
    let was = volume(&b);
    let edges = PART.along_cut(&b, 0.9);
    let made = blend(&b, Blend::Round, &edges, &[1.1], &[], Corners::Filled);
    assert!(made.is_err(), "{made:?}");
    assert!((volume(&b) - was).abs() < 1e-9);
}

/// A plate 18 by 14 by 5 whose corner is cut at 45 degrees from the edge of a boss flush with its
/// side, `off` past that edge: the boss's foot and top rounded by `r`, then its end, then the cut's
/// edges, which run on from the floor over the end's round.
fn plate_cut_beside_a_boss(r: f64, off: f64) -> (Body, Blended) {
    let (w, d, y, long, up) = (18.0, 14.0, 9.5, 4.0, 2.0);
    let slant = d - y;
    let outline = [
        [0.0, 0.0],
        [w, 0.0],
        [w, y + off],
        [w - slant, d + off],
        [0.0, d + off],
    ];
    let plate = built(move |k| {
        let mut curves = Vec::new();
        for i in 0..outline.len() {
            let (a, c) = (outline[i], outline[(i + 1) % outline.len()]);
            curves.push(Curve::from(create_line_segment(
                Vec3::new(a[0], a[1], 0.0),
                Vec3::new(c[0], c[1], 0.0),
            )?));
        }
        let refs: Vec<Option<&Curve>> = curves.iter().map(Some).collect();
        create_taper_extrude(k, &refs, 5.0, 0.0, 3, false)
    });
    let boss = make_box([w - long, 3.0, 5.0], [long, y - 3.0, up]).unwrap();
    let b = boolean(plate, boss, BooleanOp::Union).unwrap().unwrap();
    let (x, m, top, g) = (
        w - long,
        w - 0.5 * long,
        5.0 + up,
        r * (1.0 - 0.5_f64.sqrt()),
    );
    let (half, side) = (5.0 + 0.5 * up, 6.0);
    let foot = [
        [m, y, top],
        [m, 3.0, top],
        [m, 3.0, 5.0],
        [m, y, 5.0],
        [x, side, 5.0],
        [x, 3.0, half],
        [x, side, top],
        [x, y, half],
    ];
    round(&b, &foot, r).unwrap();
    let end = [
        [w, 3.0, half],
        [w, 3.0 + g, top - g],
        [w, side, top],
        [w, y - g, top - g],
        [w, y, half],
    ];
    round(&b, &end, r).unwrap();
    // the edge the end's round has on the cut's plane, between the floor and the upright edge
    let on_plane = {
        let (k, brep) = kernel_copy(&b);
        let q = Vec3::new(w - 0.355 * r, y + 0.355 * r, 5.0 - 0.055 * r);
        brep.edge_list()
            .iter()
            .map(|&e| {
                solidcore::query::api_queries::edge_closest_point(&k, &brep, e, q)
                    .unwrap()
                    .closest
                    .distance
            })
            .enumerate()
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
            .0
    };
    let (floor, upright) = ([w - 2.0 * r, y + 2.0 * r, 5.0], [w, y, 2.5]);
    let edges = [edge_at(&b, floor), edge_at(&b, upright), on_plane];
    let made = blend(&b, Blend::Round, &edges, &[r], &[], Corners::Filled)
        .unwrap_or_else(|e| panic!("r {r} off {off}: {e:?}"));
    (b, made)
}

/// The cut a hair to either side of the boss's edge, within the tolerance, comes out as the one
/// that meets it.
#[test]
fn a_round_rolls_over_a_foot_round_beside_a_cut_a_hair_off_its_boss() {
    all_fixes();
    for r in [0.7, 0.85] {
        let (exact, made) = plate_cut_beside_a_boss(r, 0.0);
        for off in [2e-8, -2e-8, 1e-7] {
            let what = format!("r {r} off {off}");
            let (b, now) = plate_cut_beside_a_boss(r, off);
            assert!(b.check(CheckLevel::All).unwrap().is_valid(), "{what}");
            assert_eq!(faces(&b), faces(&exact), "{what}");
            assert_eq!(now.made.len(), made.made.len(), "{what}");
            let gap = volume(&b) - volume(&exact);
            assert!(gap.abs() < 1e-5, "{what}: {gap}");
        }
    }
}
