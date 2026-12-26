//! A fillet, chamfer or dogbone saves with each picked edge the faces that were merged into the two
//! faces it lies between (`merged` in `edge_refs`, two lists of face names, left out when both are
//! empty). An edit that parts a merged face parts the edge too, and these names find its other
//! parts. A design saved before has no such lists: its blends find the edge between the two faces
//! they name and nothing more, as they always did, until the edges are picked again, so no step is
//! needed. The last release opens a design with this change with a warning about the newer format;
//! it finds the edges by their names alone.
