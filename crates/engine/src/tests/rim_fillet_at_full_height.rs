use super::*;
use solidcraft_derive::json;

/// The part under test: a 20 x 20 x 5 plate (x and y from -10 to 10, z from -5 to 0) with a
/// 3.2 x 2.4 block (x -1.6 to 1.6, y -1.2 to 1.2) joined on top of it, `height` high, its four
/// upright edges rounded at `corner` (`0`: left sharp), then the whole rim of the block's top
/// (four lines and four arcs of radius `corner` at z = `height`) rounded at `radius` in one
/// feature: the session, or why the rim's round was refused.
fn plated_block(corner: f64, radius: f64, height: f64) -> std::result::Result<Session, String> {
    let mut s = Session::default();
    run(&mut s, "solid.box", json!({"corner": [-10, -10, -5], "length": 20, "width": 20, "height": 5, "body_name": "Plate"}));
    run(&mut s, "solid.box", json!({"corner": [-1.6, -1.2, 0], "length": 3.2, "width": 2.4, "height": height, "operation": "join"}));
    let mut rim = vec![json!([1.6, 0, height]), json!([-1.6, 0, height]), json!([0, 1.2, height]), json!([0, -1.2, height])];
    if corner > 0.0 {
        let u = corner * std::f64::consts::FRAC_1_SQRT_2;
        run(
            &mut s,
            "solid.fillet",
            json!({
                "edges": [[1.6, 1.2, height / 2.0], [1.6, -1.2, height / 2.0], [-1.6, 1.2, height / 2.0], [-1.6, -1.2, height / 2.0]],
                "radius": corner,
                "body": "Plate",
            }),
        );
        // the middle of each corner arc, 45 degrees round the upright edge's round
        for (x, y) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
            rim.push(json!([1.6 - corner + x * u, 1.2 - corner + y * u, height]));
        }
    }
    s.execute("solid.fillet", &json!({"edges": rim, "radius": radius, "body": "Plate"})).map_err(|e| e.to_string())?;
    Ok(s)
}

/// The volume of the one body, which must be valid.
fn valid_volume(s: &mut Session) -> f64 {
    {
        let state = s.model.state();
        let body = &state.body("Plate").unwrap().body;
        assert!(body.validity().is_empty(), "{:?}", body.validity());
    }
    run(s, "inspect.measure", json!({}))["total"]["volume_mm3"].as_f64().unwrap()
}

/// The numbers of `model.faces`' `surface_type`s of the body.
fn face_types(s: &mut Session) -> std::collections::BTreeMap<String, usize> {
    let faces = run(s, "model.faces", json!({"body": "Plate"}));
    let mut counts = std::collections::BTreeMap::new();
    for face in faces["faces"].as_array().cloned().unwrap_or_default() {
        *counts.entry(face["surface_type"].as_str().unwrap_or_default().to_owned()).or_insert(0) += 1;
    }
    counts
}

/// The rim round of a block on a plate reaches exactly down to the block's foot at `H = r`: its
/// lower rail lies on the block's own bottom edges, where the wall meets the plate, and the wall
/// faces and the corner cylinders vanish whole. It builds as the limit of the rounds just above
/// it: the extra slab of the block between the two heights, its foot section 3.2 * 2.4 - (4 - pi)
/// c^2, is all that the volumes differ by. Below `H = r` the round would run past the wall into
/// the plate, which stays refused; a round wider than the block (2 r past its width) is no part
/// at all.
#[test]
fn rim_fillet_at_full_height() {
    let check = |corner: f64, radius: f64, builds: &[f64], refused: &[f64]| {
        for &height in builds {
            let mut s = plated_block(corner, radius, height).unwrap_or_else(|e| panic!("c {corner} r {radius} H {height}: {e}"));
            let volume = valid_volume(&mut s);
            let types = face_types(&mut s);
            eprintln!("c {corner} r {radius} H {height}: {volume} {types:?}");
        }
        for &height in refused {
            match plated_block(corner, radius, height) {
                Ok(mut s) => panic!("c {corner} r {radius} H {height} built: {}", valid_volume(&mut s)),
                Err(why) => {
                    eprintln!("c {corner} r {radius} H {height} refused: {why}");
                    assert!(why.contains("larger than the faces beside its edges allow"), "c {corner} r {radius} H {height}: {why}");
                }
            }
        }
    };
    // what builds today, the coincidence H = r included, and the heights under it refused
    check(0.3, 0.6, &[0.6, 0.606, 0.72, 0.9, 1.8, 2.0, 5.0], &[0.54]);
    check(0.3, 0.35, &[0.35, 0.3535, 0.42, 0.525, 1.05], &[0.315]);
    // 2 r = 3 is wider than the block's 2.4: no round of it can be a part, at any height
    check(1.0, 1.5, &[], &[1.35, 1.5, 2.0, 3.0, 4.5]);
    // the corner round no wider than the rim's, its ball still fitting the corner cylinders
    check(0.3, 0.3, &[0.3], &[]);
    check(0.5, 0.3, &[0.3], &[]);
    // no corner rounds at all: the walls vanish at the foot, their corners sharp
    check(0.0, 0.6, &[0.6], &[]);
    check(0.0, 0.35, &[0.35], &[]);

    // the limit at H = r: each round keeps its quarter section, so the volumes differ by the
    // block's foot section times the little the taller one adds
    for (corner, radius) in [(0.3, 0.6), (0.3, 0.35), (0.3, 0.3), (0.5, 0.3), (0.0, 0.6), (0.0, 0.35)] {
        let volume = |h: f64| {
            let mut s = plated_block(corner, radius, h).unwrap_or_else(|e| panic!("c {corner} r {radius} H {h}: {e}"));
            valid_volume(&mut s)
        };
        let (at, above) = (volume(radius), volume(radius * 1.0001));
        let slab = (3.2 * 2.4 - (4.0 - PI) * corner * corner) * radius * 0.0001;
        assert!((above - at - slab).abs() < 1e-3, "c {corner} r {radius}: {at} to {above}, a slab of {slab}");
    }

    // at H = r nothing of the walls or the corner cylinders is left: the plate's six planes and
    // the block's top, the four wall rounds, the four corner patches
    for (corner, radius) in [(0.3, 0.6), (0.3, 0.35)] {
        let mut s = plated_block(corner, radius, radius).unwrap_or_else(|e| panic!("c {corner} r {radius}: {e}"));
        let types = face_types(&mut s);
        let count = |kind: &str| types.get(kind).copied().unwrap_or(0);
        assert_eq!((count("plane"), count("cylinder"), types.values().sum::<usize>()), (7, 4, 15), "c {corner} r {radius}: {types:?}");
    }
}
