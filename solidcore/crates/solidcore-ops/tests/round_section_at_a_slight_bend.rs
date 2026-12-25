//! Rounds of a tangent chain that share a section where the chain's edges meet at a slight
//! bend, well inside the tangency tolerance: a straight edge that runs into a corner's arc a
//! hair past the arc's tangent point.
//!
//! The section is the end arc of one round. It is square to that round's edge, so on the
//! other round it leans by the bend: at the angle `a` round a cylinder of radius `r` it stands
//! `r bend (1 - cos a)` along the axis, a wave in the cylinder's (u, v). Its trim there was the
//! straight line between its ends, up to a fifth of `r bend` off the edge, and a later step that
//! put the body's faces together again refused the edge.
#![allow(clippy::unwrap_used, clippy::panic)] // test
#![allow(clippy::disallowed_methods)] // the closed forms the tests check against

mod common;

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use common::{edge_at, kernel_copy};
use solidcore::math::Point2;
use solidcore::topology::{edge, edgeuse::p1 as eu};
use solidcore_ops::blend::{blend, Blend, Corners};
use solidcore_ops::sweep::{extrude, Curve, DraftCorner};
use solidcore_ops::{Body, CheckLevel};

const LONG: f64 = 30.0;
const WIDE: f64 = 20.0;
const HIGH: f64 = 4.0;

/// A plate with one corner on an arc of radius `corner` whose start, where the long side runs
/// into it, lies `past` along the side from the arc's tangent point (negative: before it).
fn plate(corner: f64, past: f64) -> Body {
    let centre = [LONG - corner, WIDE - corner];
    let from = FRAC_PI_2 - (past / corner).asin();
    let start = [
        centre[0] + corner * from.cos(),
        centre[1] + corner * from.sin(),
    ];
    let line = |a: [f64; 2], b: [f64; 2]| Curve::Line {
        start: [a[0], a[1], 0.0],
        end: [b[0], b[1], 0.0],
    };
    extrude(
        &[
            line([0.0, 0.0], [LONG, 0.0]),
            line([LONG, 0.0], [LONG, centre[1]]),
            Curve::Arc {
                center: [centre[0], centre[1], 0.0],
                axis: [0.0, 0.0, 1.0],
                reference: [1.0, 0.0, 0.0],
                radius: corner,
                start: 0.0,
                end: from,
            },
            line(start, [0.0, WIDE]),
            line([0.0, WIDE], [0.0, 0.0]),
        ],
        [0.0, 0.0, 1.0],
        HIGH,
        0.0,
        DraftCorner::default(),
        true,
    )
    .unwrap()
}

/// The farthest any use's trim, on its face, stands from its edge at the same parameter, less
/// the edge's tolerance, over 32 steps of every edge; and how many trims were measured.
fn worst_past_tolerance(b: &Body) -> (f64, usize) {
    let (k, brep) = kernel_copy(b);
    let (mut worst, mut measured) = (f64::NEG_INFINITY, 0);
    for &e in brep.edge_list() {
        let ivl = edge::interval(&brep, e).unwrap();
        let tolerance = edge::tolerance(&brep, e).unwrap();
        let curve = edge::curve(&brep, e).unwrap().unwrap();
        for u in edge::edgeuses(&brep, e, None, None).unwrap() {
            let Some(uv) = brep.edgeuse(u).unwrap().uv_trim_curve.as_ref() else {
                continue;
            };
            let face = eu::face(&brep, u).unwrap().unwrap();
            let surface = brep.face(face).unwrap().surface.as_ref().unwrap();
            for i in 0..=32 {
                let t = ivl.evaluate(f64::from(i) / 32.0);
                let p = uv.evaluate_point(&k, t).unwrap();
                let on = surface.evaluate_point(&k, Point2::new(p.x, p.y)).unwrap();
                let off = on.distance(curve.evaluate_point(&k, t).unwrap());
                worst = f64::max(worst, off - tolerance);
            }
            measured += 1;
        }
    }
    (worst, measured)
}

/// The top's long side, picked on its own, takes the arc and the short side with it. Every trim
/// of the result lies on its edge within the edge's tolerance, and the volume is the round's
/// section taken along the three edges (Pappus round the corner), which the bend changes by less
/// than its own size.
#[test]
fn a_section_shared_across_a_slight_bend_lies_on_both_rounds() {
    for (corner, round) in [(2.0, 1.0), (5.0, 1.5), (3.0, 2.0)] {
        for past in [0.0, 6e-4, 1.5e-3, 3e-3] {
            let b = plate(corner, past);
            let before = b.volume(1e-9).unwrap();
            let mid = (FRAC_PI_4.cos(), FRAC_PI_4.sin());
            let edges = [
                edge_at(&b, [10.0, WIDE, HIGH]),
                edge_at(
                    &b,
                    [
                        LONG - corner + corner * mid.0,
                        WIDE - corner + corner * mid.1,
                        HIGH,
                    ],
                ),
                edge_at(&b, [LONG, 5.0, HIGH]),
            ];
            blend(&b, Blend::Round, &edges, &[round], &[], Corners::Filled)
                .unwrap_or_else(|e| panic!("corner {corner} past {past}: {e:?}"));
            let report = b.check(CheckLevel::All).unwrap();
            assert!(report.is_valid(), "corner {corner} past {past}: {report}");
            let area = (1.0 - FRAC_PI_4) * round * round;
            // the section's centroid from the side it is cut from
            let inside =
                round * (10.0 - 3.0 * std::f64::consts::PI) / (3.0 * (4.0 - std::f64::consts::PI));
            let along = (LONG - corner) + (WIDE - corner) + FRAC_PI_2 * (corner - inside);
            let took = before - b.volume(1e-9).unwrap();
            assert!(
                (took - area * along).abs() < 1e-6 + area * past,
                "corner {corner} past {past}: took {took}, not {}",
                area * along
            );
            let (worst, measured) = worst_past_tolerance(&b);
            assert!(measured > 20, "only {measured} trims measured");
            assert!(
                worst <= 0.0,
                "corner {corner} past {past}: a trim is {worst} past its edge's tolerance"
            );
        }
    }
}
