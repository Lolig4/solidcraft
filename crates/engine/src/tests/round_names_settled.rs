use super::*;
use crate::cmd::open_saved_model::Recheck;
use solidcraft_derive::json;

/// #36528: a design whose step has an older build's name for the top of a block, as a piece of the
/// round beside it, is changed while it is still rebuilt beside the window. The step gets the top's
/// name all the same, in the changed design and in the step to undo: the copy is the top of the
/// longer block, 48 x 30 mm², and undone that of the block as it was, 38 x 30 mm².
#[test]
fn a_design_changed_before_its_rebuild_ends_gets_the_names_of_today() {
    let mut s = Session::default();
    run(&mut s, "parameters.add", json!({"name": "long", "expression": "40 mm"}));
    run(&mut s, "solid.box", json!({"length": "long", "width": 30, "height": 10, "body_name": "Body1"}));
    run(&mut s, "solid.fillet", json!({"edges": [[40, 15, 10]], "radius": 2}));
    let copy = json!({"faces": [[20, 15, 10]], "distance": 0, "body": "Body1", "body_name": "Copy", "name": "Copied"});
    run(&mut s, "surface.offset", copy);
    let mut doc: Value = serde_json::from_str(&s.doc.to_json()).unwrap();
    let copied = doc["features"].as_array_mut().unwrap().iter_mut().find(|f| f["name"] == "Copied").unwrap();
    assert_eq!(copied["face_names"], json!(["F1:+z"]));
    copied["face_names"] = json!(["F2:blend(F1:+x|F1:+z)#3"]);
    doc["rounds_named_before"] = json!(true);

    let mut s = Session::new(solidcraft_doc::Document::from_json(&doc.to_string()).unwrap());
    s.refresh();
    let copied = |s: &Session| s.doc.find_feature("Copied").unwrap().clone();
    let fails = |s: &Session| s.model.result(copied(s).id).unwrap().error.is_some();
    assert!(fails(&s), "the name finds nothing now");
    s.recheck = Recheck::start_named(s.doc.clone(), None, s.model.state(), s.validation());
    run(&mut s, "parameters.change", json!({"name": "long", "expression": "50 mm"}));
    assert!(fails(&s) && s.rechecking());
    s.settle_recheck(true);
    let area = |s: &Session| solidcraft_kernel::measure(&s.model.state().body("Copy").unwrap().body).unwrap().area;
    assert!(!fails(&s) && copied(&s).face_names == ["F1:+z"], "{:?}", copied(&s).face_names);
    assert!((area(&s) - 48.0 * 30.0).abs() < 1e-6, "{}", area(&s));
    assert!(!s.doc.rounds_named_before && s.undo.iter().all(|step| !step.doc.rounds_named_before));
    run(&mut s, "edit.undo", json!({}));
    assert!(!fails(&s) && copied(&s).face_names == ["F1:+z"], "undone: {:?}", copied(&s).face_names);
    assert!((area(&s) - 38.0 * 30.0).abs() < 1e-6, "undone: {}", area(&s));
}

/// The wall a split along an arc leaves is named by its number among the faces, which an edit
/// elsewhere on the body can change. The round between the top and that wall stays on its edge when
/// the piece also gets wider, and says that it was found where it lies. Between two such walls the
/// place alone does not tell which one was rounded, and the round is refused.
#[test]
fn a_round_on_the_wall_of_a_curved_split_stays_when_the_piece_grows_and_the_wall_is_renumbered() {
    for (curves, pick, is_told) in [(&["bow"][..], [16, 5, 10], true), (&["low", "high"], [15, 3, 10], false)] {
        let mut s = Session::default();
        run(&mut s, "parameters.add", json!({"name": "wide", "expression": "10 mm"}));
        run(&mut s, "solid.box", json!({"length": 40, "width": "wide", "height": 10, "corner": [0, 0, 0], "body_name": "Block"}));
        let sketch = run(&mut s, "sketch.create", json!({"plane": "XY"}))["sketch"].as_u64().unwrap();
        run(&mut s, "sketch.arc.three_point", json!({"start": [12, -5], "end": [12, 15], "through": [16, 5], "id": "bow"}));
        run(&mut s, "sketch.arc.three_point", json!({"start": [12, -5], "end": [14, 6], "through": [15, 3], "id": "low"}));
        run(&mut s, "sketch.arc.three_point", json!({"start": [14, 6], "end": [12, 15], "through": [15, 11], "id": "high"}));
        run(&mut s, "sketch.finish", json!({}));
        run(&mut s, "solid.split_body", json!({"body": "Block", "sketch": sketch, "curves": curves, "extend": false}));
        // The piece beyond the arcs.
        let piece = s
            .model
            .state()
            .bodies
            .iter()
            .find(|b| {
                let around = b.mesh().bounds();
                around.min.x > 1.0 && around.min.x < 20.0
            })
            .unwrap()
            .name
            .clone();
        run(&mut s, "solid.fillet", json!({"body": piece, "edges": [pick], "radius": 1, "name": "Round"}));
        let round = |s: &Session| s.doc.find_feature("Round").unwrap().clone();
        let saved = round(&s).edge_names.first().cloned().unwrap();
        let wall = saved.split('|').find(|face| face.contains(":face:")).unwrap_or_else(|| panic!("{saved}")).to_string();
        let maker = wall.split(':').next().unwrap();
        for (name, is_kept) in [(saved.clone(), true), (saved.replace(&wall, &format!("{maker}:face:99")), is_told)] {
            let mut doc: Value = serde_json::from_str(&s.doc.to_json()).unwrap();
            let feature = doc["features"].as_array_mut().unwrap().iter_mut().find(|f| f["name"] == "Round").unwrap();
            feature["edge_names"] = json!([name]);
            let mut s = Session::new(solidcraft_doc::Document::from_json(&doc.to_string()).unwrap());
            run(&mut s, "parameters.change", json!({"name": "wide", "expression": "12 mm"}));
            let result = s.model.result(round(&s).id).unwrap().clone();
            assert_eq!(result.error.is_none(), is_kept, "{curves:?} {name}: {:?}", result.error);
            if is_kept {
                let volume = |s: &Session| solidcraft_kernel::measure(&s.model.state().body(&piece).unwrap().body).unwrap().volume;
                let mut plain = Session::new(solidcraft_doc::Document::from_json(&doc.to_string()).unwrap());
                run(&mut plain, "parameters.change", json!({"name": "wide", "expression": "12 mm"}));
                run(&mut plain, "timeline.suppress", json!({"features": ["Round"], "suppressed": true}));
                let removed = volume(&plain) - volume(&s);
                // The round of a 1 mm radius along one arc.
                assert!((0.8..3.2).contains(&removed), "{name}: {removed}");
                let is_noted = result.warning.is_some_and(|w| w.contains("found by geometry"));
                assert_eq!(is_noted, name != saved, "{name}");
            }
        }
    }
}
