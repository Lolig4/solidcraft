//! Offset Face on a plate's flat side where it touches a round at a cusp: moved inwards, the side
//! crosses the round twice, once inside the body (the new corner) and once beyond the cusp, on the
//! round's continuation outside the body.

use super::*;
use cad_geom::det::DetMath;

/// A box 12 x 6 x 5 from x = -12, cut by a cylinder of radius `r` whose top touches the side y = 6
/// at x = 0, and by a box below y = 6 - r past x = -r.
fn part(r: f64) -> Session {
    let mut s = Session::default();
    run(&mut s, "solid.box", json!({"length": 12, "width": 6, "height": 5, "corner": [-12, 0, 0], "body_name": "P"}));
    run(&mut s, "solid.cylinder", json!({"base": [0.0, 6.0 - r, -1.0], "radius": r, "height": 8, "operation": "cut"}));
    run(&mut s, "solid.box", json!({"length": r + 1.0, "width": 20.0, "height": 8.0, "corner": [-r, 6.0 - r - 20.0, -1.0], "operation": "cut"}));
    let (got, want) = (volume(&mut s), 5.0 * ((12.0 - r) * (6.0 - r) + 12.0 * r - arc(r, r)));
    assert!(rel(got, want) < 1e-9, "r {r} as drawn: {got} against {want}");
    s
}

/// `∫₀^w √(r² - u²) du`, the round's share of the material below the side.
fn arc(r: f64, w: f64) -> f64 {
    w * (r * r - w * w).sqrt() / 2.0 + r * r / 2.0 * (w / r).det_asin()
}

/// The volume with the side y = 6 moved in by `d`: the band below the round, and above it the box
/// less the slot the round cuts.
fn volume_with(r: f64, d: f64) -> f64 {
    5.0 * ((12.0 - r) * (6.0 - r) + 12.0 * (r + d) - arc(r, r + d))
}

/// The volume with the sides x = -12, y = 0 and y = 6 all moved in by `d` in one feature.
fn volume_with_three_sides(r: f64, d: f64) -> f64 {
    5.0 * ((12.0 + d - r) * (6.0 - r + d) + (12.0 + d) * (r + d) - arc(r, r + d))
}

/// `P`'s box as `[xmin, ymin, zmin, xmax, ymax, zmax]`.
fn bbox(s: &mut Session) -> [f64; 6] {
    let m = run(s, "inspect.measure", json!({"bodies": ["P"]}));
    let b = &m["bodies"][0]["bbox"];
    let axis = |k: &str, i: usize| b[k][i].as_f64().unwrap_or(f64::NAN);
    [axis("min", 0), axis("min", 1), axis("min", 2), axis("max", 0), axis("max", 1), axis("max", 2)]
}

/// What is wrong with `P` when it should be `want` in its box: its edges (15 of them, each joining
/// two faces, no vertex used once), and the box.
fn spurs_and_edges(s: &mut Session, want: [f64; 6], when: &str) -> Vec<String> {
    let mut wrong = Vec::new();
    let rows = run(s, "model.edges", json!({"body": "P"}))["edges"].as_array().cloned().unwrap_or_default();
    let shown: Vec<String> = rows.iter().map(|e| format!("{} {:?}", e["name"].as_str().unwrap_or("none"), e["mid"])).collect();
    if rows.len() != 15 {
        wrong.push(format!("{when}: {} edges, want 15: {shown:?}", rows.len()));
    }
    // an edge with one face on both its sides is the spur: a named edge whose name names one face
    for e in &rows {
        let Some(name) = e["name"].as_str() else { continue };
        if !name.contains('|') {
            wrong.push(format!("{when}: edge `{name}` has one face on both sides: {shown:?}"));
        }
    }
    // a spur's tip is an end of one edge only
    let mut ends: Vec<([i64; 3], usize)> = Vec::new();
    for e in &rows {
        for k in ["start", "end"] {
            let Some(p) = e[k].as_array() else { continue };
            let at = [0, 1, 2].map(|i| (p[i].as_f64().unwrap_or(f64::NAN) * 1e6).round() as i64);
            match ends.iter_mut().find(|(q, _)| *q == at) {
                Some((_, n)) => *n += 1,
                None => ends.push((at, 1)),
            }
        }
    }
    if let Some((at, n)) = ends.iter().find(|(_, n)| *n < 2) {
        wrong.push(format!("{when}: a vertex used by {n} edge(s) at {at:?}: {shown:?}"));
    }
    let got = bbox(s);
    if got.iter().zip(want).any(|(g, w)| (g - w).abs() > 1e-6) {
        wrong.push(format!("{when}: box {got:?}, want {want:?}"));
    }
    wrong
}

/// A side tangent to a round at a cusp, moved inwards, crosses the round at `-t` and `+t`; only the
/// crossing at `-t` is a corner of the body, the other lying on the round's continuation outside
/// it. Where the other was taken, the side carried an edge from `-t` to `+t` with itself on both
/// its sides and the box reached `+t`: R 3 by -0.1 gave 16 edges and +0.7681 for 15 and -0.7681,
/// the volume and the seven faces right.
#[test]
fn a_side_moved_in_off_a_cusp_keeps_the_corner_that_is_in_the_body() {
    let mut wrong = Vec::new();
    for r in [1.0, 2.0, 3.0, 5.0] {
        for d in [-0.03_f64, -0.1, -0.3] {
            let t = (r * r - (r + d) * (r + d)).sqrt();
            let when = format!("r {r} by {d}");
            let mut s = part(r);
            run(&mut s, "solid.offset_face", json!({"body": "P", "faces": [[-11, 6, 2.5]], "distance": d}));
            let (got, want) = (volume(&mut s), volume_with(r, d));
            if rel(got, want) >= 1e-9 {
                wrong.push(format!("{when}: volume {got}, want {want}"));
            }
            wrong.extend(spurs_and_edges(&mut s, [-12.0, 0.0, 0.0, -t, 6.0 + d, 5.0], &when));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same with the sides x = -12, y = 0 and y = 6 moved inwards in one feature, the cusp's
/// crossing at `-t` still the body's one corner.
#[test]
fn three_sides_moved_in_one_feature_keep_the_corner_at_the_cusp() {
    let mut wrong = Vec::new();
    for r in [1.0, 2.0, 3.0, 5.0] {
        for d in [-0.03_f64, -0.1, -0.3] {
            let t = (r * r - (r + d) * (r + d)).sqrt();
            let when = format!("r {r} by {d}");
            let mut s = part(r);
            run(&mut s, "solid.offset_face", json!({"body": "P", "faces": [[-12, 3, 2.5], [-11, 6, 2.5], [-11, 0, 2.5]], "distance": d}));
            let (got, want) = (volume(&mut s), volume_with_three_sides(r, d));
            if rel(got, want) >= 1e-9 {
                wrong.push(format!("{when}: volume {got}, want {want}"));
            }
            wrong.extend(spurs_and_edges(&mut s, [-12.0 - d, -d, 0.0, -t, 6.0 + d, 5.0], &when));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
