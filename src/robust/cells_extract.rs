// robust/cells_extract.rs — Turning the arrangement's cell labels into the
// result's boundary.
//
// Split out of `cells.rs` (which builds the cell complex and propagates the
// winding numbers) purely to keep both files within the project's file-length
// limit; the two halves are re-exported as one `cells` API. Everything here
// depends on `cells` for the complex, the walls, and the per-cell windings,
// and on `intersection_graph` for the pieces it emits.

use super::cells::{CellComplex, Wall, Windings, ANTI, NORMAL};
use super::intersection_graph::{IntersectionGraph, Piece};
use crate::types::{OpType, WindingRule};

pub use crate::region::in_result;

/// The boundary of the result: every wall whose two cells disagree about
/// containment, wound so its normal points out of the solid.
///
/// Orientation is *derived* from the cell labels rather than inherited from
/// the input face. That is what makes the output closed and consistently
/// oriented no matter how the input was wound — an inverted region of a
/// self-intersecting scan still lands in the right cells, and its emitted
/// orientation is corrected on the way out. One representative per wall is
/// emitted, so a coincident stack contributes a single face, and the emitted
/// triangle keeps that representative's provenance (`mesh`, `tri`): the
/// lowest-index piece of the stack. The graph emits every piece of operand P
/// before any of Q, so where coplanar faces of both operands coincide and the
/// wall survives, P's face supplies the output triangle — the same face the
/// fast engine keeps there (its symbolic perturbation expands P for a union
/// and shrinks it otherwise, so a surviving coincident face is always P's).
/// `flipped` records when the emitted winding reverses the representative's.
pub fn extract(
    graph: &IntersectionGraph,
    complex: &CellComplex,
    wind: &Windings,
    op: OpType,
    rule: WindingRule,
) -> Vec<Piece> {
    let mut out = Vec::new();
    for &Wall { rep, .. } in &complex.walls {
        let (cn, ca) = (complex.cell(rep, NORMAL), complex.cell(rep, ANTI));
        if cn == ca || !wind.known[cn] || !wind.known[ca] {
            continue;
        }
        let piece = &graph.pieces[rep];
        let Some((vi, flipped)) =
            crate::region::boundary(op, rule, wind.w[cn], wind.w[ca], piece.vi)
        else {
            continue;
        };
        out.push(Piece {
            mesh: piece.mesh,
            tri: piece.tri,
            vi,
            flipped,
        });
    }
    out
}
