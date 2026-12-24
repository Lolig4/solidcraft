//! A concave round whose contact line crosses a scallop cut into the side of its flat face: the
//! round keeps its radius and the scallop's wall is carried up into it.

use solidcore_record::{Loop2, Plane, Region2, Vec2, Vec3};

use crate::{
    build::{box_solid, cylinder, extrude},
    fillet_removing, measure,
    ops::boolean,
    Body, BoolOp, FilletTurn,
};

/// The ledge's width and height, the scallop's radius, the distance of its axis off the ledge's
/// side and the level it starts from.
const W: f64 = 3.0;
const H: f64 = 8.0;
const HOLE: f64 = 5.0;
const OFF: f64 = 3.5;
const FLOOR: f64 = 3.0;
/// The rib's face the round runs along, and the scallop's axis.
const FACE: f64 = 20.0;
const AXIS: f64 = 15.5;

/// A ledge 34 x 3 x 8 with a scallop from z = 3 up in its side y = 0, and a rib flush across it
/// from x = 20 to 27. `lean` is how far the far end of the rib's face stands off square, as the
/// rounding of a drawn part leaves it. `side` -1 mirrors the whole in x.
fn ledge(side: f64, lean: f64) -> Body {
    let x = |x: f64| side * x;
    let slab = box_solid(Vec3::new(x(0.0).min(x(34.0)), 0.0, 0.0), Vec3::new(x(0.0).max(x(34.0)), W, H)).unwrap();
    let hole = cylinder(Vec3::new(x(AXIS), -OFF, FLOOR), Vec3::Z, HOLE, H - FLOOR).unwrap();
    let cut = boolean(&slab, &hole, BoolOp::Cut).unwrap().unwrap();
    let xy = Plane { origin: Vec3::new(0.0, 0.0, H), x: Vec3::X, y: Vec3::Y };
    let mut outline = [Vec2::new(x(FACE), 0.0), Vec2::new(x(27.0), 0.0), Vec2::new(x(27.0), W), Vec2::new(x(FACE + lean), W)];
    if side < 0.0 {
        outline.reverse();
    }
    let rib = extrude(&xy, &[Region2 { outer: Loop2::polygon(&outline), holes: vec![] }], 0.0, 6.0).unwrap().pop().unwrap();
    boolean(&cut, &rib, BoolOp::Union).unwrap().unwrap()
}

/// What the round of radius `r` adds: the corner's section over the ledge's width, less what of it
/// stands over the scallop (the section's height at each x times how far the scallop reaches into
/// the ledge there).
fn added(r: f64) -> f64 {
    let height = |x: f64| r - (r * r - (x - (FACE - r)).powi(2)).max(0.0).sqrt();
    let reach = |x: f64| ((HOLE * HOLE - (x - AXIS).powi(2)).max(0.0).sqrt() - OFF).clamp(0.0, W);
    let half = (HOLE * HOLE - OFF * OFF).sqrt();
    let (lo, hi) = ((FACE - r).max(AXIS - half), FACE.min(AXIS + half));
    let n = 200_000;
    let step = (hi - lo) / f64::from(n);
    let over: f64 = (0..n).map(|i| lo + (f64::from(i) + 0.5) * step).map(|x| height(x) * reach(x) * step).sum();
    (1.0 - std::f64::consts::FRAC_PI_4) * r * r * W - over
}

#[test]
fn a_concave_round_over_a_scallop_keeps_its_radius() {
    for side in [1.0, -1.0] {
        for lean in [0.0, 1e-6, -1e-6, 2e-5, -2e-5] {
            for r in [1.5, 3.0, 4.5] {
                let case = format!("side {side}, lean {lean}, r {r}");
                let body = ledge(side, lean);
                let pick = Vec3::new(side * FACE, W / 2.0, H);
                let (out, gone) = fillet_removing(&body, &[pick], r, FilletTurn::Mitre).unwrap_or_else(|e| panic!("{case}: {e}"));
                assert!(gone.is_empty(), "{case}: {gone:?}");
                assert!(out.validity().is_empty(), "{case}: {:?}", out.validity());
                let (before, after) = (measure(&body).unwrap(), measure(&out).unwrap());
                let grew = after.volume - before.volume;
                // a leaning face moves the section by less than the lean's own size times the width
                let tol = 1e-8 * after.volume + 4.0 * lean.abs();
                assert!(after.shells == 1 && (grew - added(r)).abs() < tol, "{case}: added {grew}, expected {}", added(r));
            }
        }
    }
}
