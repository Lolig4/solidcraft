//! A round as wide as the upright corner round it runs over: a boss's rim is rounded by the radius
//! its corner already has.
//!
//! The ball's centre then stands on the corner round's own axis, so where on that round it touches
//! is not told by the centre. With the rim drawn a hair beside the walls, as an outline drawn
//! anew over an older body is, the contact's angle was what rounding left, off the quarter the
//! round covers all along the edge. The round was taken to roll on to the flat wall and refused as
//! larger than the faces beside it allow.
#![allow(clippy::unwrap_used, clippy::panic)] // test
#![allow(clippy::disallowed_methods)] // the closed forms the tests check against

mod common;

use std::f64::consts::{FRAC_PI_4, PI};

use common::{all_fixes, edge_at, volume};
use solidcore_ops::blend::{blend, Blend, Corners};
use solidcore_ops::boolean::boolean;
use solidcore_ops::sweep::{extrude, Curve, DraftCorner};
use solidcore_ops::{make_box, Body, BooleanOp, CheckLevel};

const PLATE: [f64; 3] = [18.0, 15.0, 2.0];

/// A boss `size` in the plate's corner at x = 0 and y = 15, flush with both sides; that corner is
/// rounded by `r` from the plate's bottom up.
#[derive(Clone, Copy, Debug)]
struct Part {
    size: [f64; 3],
    r: f64,
}

impl Part {
    /// The part, its boss first drawn 2 higher and then cut down to size by an outline drawn anew:
    /// the outline's back side starts on the wall and is `off` past it at x = 0, its corner on an
    /// arc of radius `r`.
    fn cut_down(self, off: f64) -> Body {
        let ([w, d, h], r) = (self.size, self.r);
        let [_, wide, floor] = PLATE;
        let (front, top) = (wide - d, floor + h);
        let plate = make_box([0.0; 3], PLATE).unwrap();
        let boss = make_box([0.0, front, floor], [w, d, h + 2.0]).unwrap();
        let b = boolean(plate, boss, BooleanOp::Union).unwrap().unwrap();
        let upright = edge_at(&b, [0.0, wide, 0.5 * top]);
        blend(&b, Blend::Round, &[upright], &[r], &[], Corners::Filled).unwrap();
        // the arc touches x = 0 and the back side, which leans by `off` over `w`
        let lean = (off / w).atan();
        let centre = [r, wide + off * (1.0 - r / w) - r / lean.cos()];
        let touch = [centre[0] + r * lean.sin(), centre[1] + r * lean.cos()];
        let line = |a: [f64; 2], b: [f64; 2]| Curve::Line {
            start: [a[0], a[1], top],
            end: [b[0], b[1], top],
        };
        let tool = extrude(
            &[
                line([0.0, front], [w, front]),
                line([w, front], [w, wide]),
                line([w, wide], touch),
                Curve::Arc {
                    center: [centre[0], centre[1], top],
                    axis: [0.0, 0.0, 1.0],
                    reference: [1.0, 0.0, 0.0],
                    radius: r,
                    start: 2.0 * FRAC_PI_4 - lean,
                    end: PI,
                },
                line([0.0, centre[1]], [0.0, front]),
            ],
            [0.0, 0.0, 1.0],
            2.0,
            0.0,
            DraftCorner::default(),
            true,
        )
        .unwrap();
        boolean(b, tool, BooleanOp::Subtract).unwrap().unwrap()
    }
}

/// The boss's rim, its two sides and the corner's arc between them, rounded by the corner's radius
/// comes out the same wherever within the tolerance the outline put it: a round's section along
/// the two sides, and at the corner the eighth of a ball that is left of the corner's quarter
/// cylinder.
#[test]
fn a_rim_round_as_wide_as_the_corner_round_it_runs_over_stays_on_it() {
    all_fixes();
    let quarter = 0.5_f64.sqrt();
    for (size, r) in [
        ([5.5, 7.0, 2.5], 0.8),
        ([7.0, 6.5, 4.0], 1.2),
        ([9.0, 8.0, 4.0], 1.6),
        ([4.0, 4.5, 3.5], 0.6),
    ] {
        for off in [0.0, -3e-9, -7e-9, -1.1e-8, -1.4e-8, -2e-8, -5e-8, 1.4e-8] {
            let part = Part { size, r };
            let what = format!("{part:?} off {off}");
            let b = part.cut_down(off);
            let ([w, d, h], [_, wide, floor]) = (size, PLATE);
            let (top, g) = (floor + h, r * (1.0 - quarter));
            let rim = [
                edge_at(&b, [0.0, wide - 0.5 * d, top]),
                edge_at(&b, [g, wide - g, top]),
                edge_at(&b, [0.5 * w, wide, top]),
            ];
            let was = volume(&b);
            let made = blend(&b, Blend::Round, &rim, &[r], &[], Corners::Filled)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(made.made.len(), 3, "{what}");
            let report = b.check(CheckLevel::All).unwrap();
            assert!(report.is_valid(), "{what}: {report}");
            let sides = (1.0 - FRAC_PI_4) * r * r * (w + d - 2.0 * r);
            let wanted = sides + PI * r * r * r / 12.0;
            let took = was - volume(&b);
            assert!(
                (took - wanted).abs() < 1e-6,
                "{what}: took {took}, not {wanted}"
            );
        }
    }
}
