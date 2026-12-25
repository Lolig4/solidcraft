//! A sketch link projecting a model face can save `curve_sides` beside `curve_edges`: for each of
//! its curves, in the same order, the names of the face across that curve's edge from the
//! projected one, without what told that face's pieces apart, and of the faces merged into it
//! (`["F1:top", "F9:bottom"]`; an empty list where that face does not follow exact history). An
//! edge that has no exact name of its own, or whose face was split or parted from one it was
//! flush with, is found again by them when the face is read after an edit. Older designs have
//! none: their links are matched as before and record them when their sketch is edited or the face
//! is projected again. The last release warns about this newer design format, opens what it can
//! read and keeps the rest: it ignores `curve_sides`.
