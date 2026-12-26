//! A flat sheet with a narrow tongue at one side, whose outer side runs on straight past the
//! tongue's mouth: thickened, it is the outline's prism.
#![allow(clippy::unwrap_used, clippy::panic)] // test
#![allow(clippy::disallowed_methods, clippy::indexing_slicing)] // the closed forms the tests check against

mod common;

use common::{all_fixes, volume};
use solidcore_ops::offset::thicken;
use solidcore_ops::sweep::{planar_faces, Curve};
use solidcore_ops::{Body, CheckLevel};

/// The sheet of the closed outline `at`.
fn sheet(at: &[[f64; 2]]) -> Body {
    let sides: Vec<Curve> = (0..at.len())
        .map(|i| {
            let (a, b) = (at[i], at[(i + 1) % at.len()]);
            Curve::Line {
                start: [a[0], a[1], 0.0],
                end: [b[0], b[1], 0.0],
            }
        })
        .collect();
    planar_faces(&sides).unwrap()
}

/// A plate `long` by 10 with a tongue 5 long and `narrow` wide at its corner x = 0, y = 10; its
/// side y = 10 is in two pieces, one of them the tongue's.
#[test]
fn a_narrow_tongue_beside_a_side_in_two_pieces_thickens_to_its_prism() {
    all_fixes();
    let mut wrong = Vec::new();
    for long in [12.0, 34.0, 90.0] {
        for narrow in [0.02, 0.11, 0.4] {
            let at = [
                [0.0, 0.0],
                [long, 0.0],
                [long, 6.0],
                [9.0, 6.0],
                [9.0, 10.0],
                [0.0, 10.0],
                [-5.0, 10.0],
                [-5.0, 10.0 - narrow],
                [0.0, 10.0 - narrow],
            ];
            let area = 6.0 * long + 4.0 * 9.0 + 5.0 * narrow;
            for both in [true, false] {
                let b = sheet(&at);
                let made = thicken(&b, 3.0, both);
                let ok = made.is_ok()
                    && b.check(CheckLevel::All).unwrap().is_valid()
                    && (volume(&b) / (3.0 * area) - 1.0).abs() < 1e-9;
                if !ok {
                    wrong.push(format!("{long} {narrow} {both}: {made:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
