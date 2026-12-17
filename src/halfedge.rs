// Half-edge storage and oriented pairing checks shared by Cargo and Verus.
// The contract concerns connectivity only. It permits coincident edges and
// disconnected fans and checks position indices, independent of property seams.
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Halfedge {
    pub start_vert: i32,
    pub end_vert: i32,
    pub paired_halfedge: i32,
    pub prop_vert: i32,
}

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn successor(i: int) -> int {
    3 * (i / 3) + (i + 1) % 3
}

pub(crate) open spec fn consistent_at(edges: Seq<Halfedge>, vertices: int, i: int) -> bool {
    let h = edges[i];
    let p = h.paired_halfedge as int;
    (h.start_vert == -1 && h.end_vert == -1 && p == -1)
    || (0 <= h.start_vert < vertices
        && 0 <= h.end_vert < vertices
        && h.end_vert == edges[successor(i)].start_vert
        && h.start_vert != h.end_vert
        && 0 <= p < edges.len()
        && edges[p].paired_halfedge == i
        && edges[p].start_vert == h.end_vert
        && edges[p].end_vert == h.start_vert)
}

pub(crate) open spec fn consistent(edges: Seq<Halfedge>, vertices: int) -> bool {
    edges.len() % 3 == 0
    && forall|i: int| 0 <= i < edges.len() ==> consistent_at(edges, vertices, i)
}
}

// Use usize throughout validation and traversal, even for malformed inputs
// larger than the range of the signed partner IDs.
#[cfg_attr(verus_keep_ghost, verus_spec(n =>
    requires i < len, len % 3 == 0,
    ensures n == successor(i as int), n < len,
))]
pub(crate) fn triangle_next(i: usize, len: usize) -> usize {
    debug_assert!(i < len && len % 3 == 0);
    if i % 3 == 2 {
        i - 2
    } else {
        i + 1
    }
}

/// Each triangle is wholly removed or has three live corners. Each live
/// edge has a reciprocal, oppositely directed partner with distinct endpoints.
/// Compare the back link as usize so a large index can never alias a small one.
#[cfg_attr(verus_keep_ghost, verus_spec(result => ensures result == consistent(edges@, vertices as int)))]
pub(crate) fn consistent_halfedges(edges: &[Halfedge], vertices: usize) -> bool {
    if edges.len() % 3 != 0 {
        return false;
    }
    let mut i = 0usize;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            edges.len() % 3 == 0,
            i <= edges.len(),
            forall|j: int| 0 <= j < i ==> consistent_at(edges@, vertices as int, j),
        decreases edges.len() - i
    ))]
    while i < edges.len() {
        let h = &edges[i];
        if !(h.start_vert == -1 && h.end_vert == -1 && h.paired_halfedge == -1) {
            let next = triangle_next(i, edges.len());
            if h.start_vert < 0
                || h.start_vert as usize >= vertices
                || h.end_vert < 0
                || h.end_vert as usize >= vertices
                || h.end_vert != edges[next].start_vert
                || h.start_vert == h.end_vert
                || h.paired_halfedge < 0
                || h.paired_halfedge as usize >= edges.len()
            {
                #[cfg(verus_keep_ghost)]
                proof! { assert(!consistent_at(edges@, vertices as int, i as int)); }
                return false;
            }
            let paired = &edges[h.paired_halfedge as usize];
            if paired.paired_halfedge < 0
                || paired.paired_halfedge as usize != i
                || h.start_vert != paired.end_vert
                || h.end_vert != paired.start_vert
            {
                #[cfg(verus_keep_ghost)]
                proof! { assert(!consistent_at(edges@, vertices as int, i as int)); }
                return false;
            }
        }
        i += 1;
    }
    true
}

/// Return the next halfedge in a complete i32-indexed triangle.
#[inline]
#[cfg_attr(verus_keep_ghost, verus_spec(r =>
    requires 0 <= current < 2147483646
    ensures r == 3 * (current as int / 3) + (current as int + 1) % 3,
            0 <= r < 2147483646
))]
pub fn next_halfedge(current: i32) -> i32 {
    let n = current + 1;
    if n % 3 == 0 {
        n - 3
    } else {
        n
    }
}

/// Return the previous halfedge in a complete i32-indexed triangle.
#[cfg_attr(verus_keep_ghost, verus_spec(r =>
    requires 0 <= current < 2147483646
    ensures r == 3 * (current as int / 3) + (current as int + 2) % 3,
            0 <= r < 2147483646
))]
pub fn prev_halfedge(current: i32) -> i32 {
    let base = current - (current % 3);
    let pos = (current % 3 + 2) % 3;
    base + pos
}

/// Overwrite two links. Callers remain responsible for any former partners.
/// No vertex or property changes, including at the two updated indices.
#[cfg_attr(verus_keep_ghost, verus_spec(
    requires
        e0 < old(halfedge)@.len(), e1 < old(halfedge)@.len(),
        e0 <= i32::MAX, e1 <= i32::MAX,
    ensures
        final(halfedge)@ == old(halfedge)@
            .update(e0 as int, Halfedge { paired_halfedge: e1 as i32, ..old(halfedge)@[e0 as int] })
            .update(e1 as int, Halfedge { paired_halfedge: e0 as i32, ..old(halfedge)@[e1 as int] }),
))]
pub fn pair_up(halfedge: &mut [Halfedge], e0: usize, e1: usize) {
    halfedge[e0].paired_halfedge = e1 as i32;
    halfedge[e1].paired_halfedge = e0 as i32;
}
