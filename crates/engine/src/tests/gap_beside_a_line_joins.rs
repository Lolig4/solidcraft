use super::*;
use solidcraft_derive::json;

/// A prism along x over `pts`, points in the plane of y and z.
fn prism(s: &mut Session, pts: &[[f64; 2]], [from, to]: [f64; 2]) {
    run(s, "sketch.create", json!({"plane": {"origin": [from, 0, 0], "x_dir": [0, 1, 0], "y_dir": [0, 0, 1]}}));
    run(s, "sketch.line", json!({"points": pts, "closed": true}));
    run(s, "sketch.finish", json!({}));
    run(s, "solid.extrude", json!({"distance": to - from, "operation": "join"}));
}

/// A block, and a leaning body held above it by a post, which touches the top of the block along
/// one line only. A filler joined into the gap between the two was refused: "the union deleted
/// face N and the solid it bounded merged into the outside". The filler is narrower than the
/// leaning body, as wide, or wider.
#[test]
fn a_filler_joins_beside_a_line_the_solid_touches_itself_along() {
    for half in [2.0, 3.0, 3.5] {
        for sunk in [false, true] {
            let mut s = Session::default();
            run(&mut s, "solid.box", json!({"corner": [-10, 0, 0], "length": 20, "width": 20, "height": 5}));
            prism(&mut s, &[[3.0, 5.0], [17.0, 5.0], [17.0, 20.0], [3.0, 20.0]], [4.0, 6.0]);
            prism(&mut s, &[[3.0, 16.0], [17.0, 16.0], [17.0, 20.0], [3.0, 20.0]], [-3.0, 5.0]);
            prism(&mut s, &[[7.0, 5.0], [15.0, 7.0], [14.0, 18.0], [5.0, 18.0]], [-3.0, 3.0]);
            let before = volume(&mut s);
            let mut filler = vec![[7.0, 5.0], [15.0, 7.0], [15.3, 5.0]];
            if sunk {
                filler.push([7.1, 3.5]);
            }
            prism(&mut s, &filler, [-half, half]);
            // new is the triangle above the block only: 8.3 long at the block's top and 2 high
            let want = before + 8.3 * 2.0 / 2.0 * 2.0 * half;
            let got = volume(&mut s);
            assert!(rel(got, want) < 1e-9, "filler {half} to each side, sunk {sunk}: {got}, by hand {want}");
            assert_eq!(run(&mut s, "inspect.measure", json!({}))["bodies"].as_array().unwrap().len(), 1);
        }
    }
}
