//! A cut or hole made now saves `measured_piece_order`: the largest measurable piece of a body it
//! splits keeps the name, whether or not the cut made a face on each piece. Older records default
//! to off and go by the face order there, as they rebuilt then.
//! Older releases open with a warning and preserve unreadable data through newer_file.
