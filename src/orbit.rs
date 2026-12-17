// Walk a single outgoing half-edge fan. The inverse of next(pair(i))
// is pair(previous(i)), so no two valid steps can merge.
#[cfg(verus_keep_ghost)]
use super::halfedge::{consistent, consistent_at, successor};
use super::halfedge::{triangle_next, Halfedge};
#[cfg(verus_keep_ghost)]
use vstd::{prelude::*, set_lib::*};

#[cfg(verus_keep_ghost)]
verus! {
fn empty_seen() -> (s: Ghost<Set<int>>)
    ensures s@ == Set::<int>::empty(),
{
    Ghost(Set::empty())
}

spec fn predecessor(edges: Seq<Halfedge>, i: int) -> int {
    edges[3 * (i / 3) + (i + 2) % 3].paired_halfedge as int
}
}

#[cfg_attr(verus_keep_ghost, verus_spec(r =>
    requires
        i < edges.len(), edges.len() % 3 == 0,
        0 <= edges@[i as int].start_vert < vertices,
    ensures
        consistent(edges@, vertices as int) ==> r.is_some(),
        r matches Some(n) ==> (
            n < edges.len()
            && n == successor(edges@[i as int].paired_halfedge as int)
            && edges@[n as int].start_vert == edges@[i as int].start_vert
            && predecessor(edges@, n as int) == i
        ),
))]
fn step(edges: &[Halfedge], vertices: usize, i: usize) -> Option<usize> {
    #[cfg(verus_keep_ghost)]
    proof! {
        if consistent(edges@, vertices as int) {
            assert(consistent_at(edges@, vertices as int, i as int));
            assert(consistent_at(edges@, vertices as int, edges@[i as int].paired_halfedge as int));
        }
    }
    let h = &edges[i];
    if h.paired_halfedge < 0
        || h.paired_halfedge as usize >= edges.len()
        || h.end_vert < 0
        || h.end_vert as usize >= vertices
        || h.end_vert == h.start_vert
    {
        return None;
    }
    let p = h.paired_halfedge as usize;
    let other = &edges[p];
    let n = triangle_next(p, edges.len());
    if other.paired_halfedge < 0
        || other.paired_halfedge as usize != i
        || other.start_vert != h.end_vert
        || other.end_vert != h.start_vert
        || edges[n].start_vert != h.start_vert
    {
        return None;
    }
    Some(n)
}

#[cfg_attr(verus_keep_ghost, verus_spec(done =>
    requires forall|i: usize| start < edges.len() && i < edges.len()
        && edges@[i as int].start_vert == edges@[start as int].start_vert
        ==> #[trigger] visit.requires((i,)),
    ensures
        consistent(edges@, vertices as int) && start < edges.len()
        && edges@[start as int].start_vert >= 0 ==> done,
))]
pub(crate) fn walk<F: FnMut(usize)>(
    edges: &[Halfedge],
    vertices: usize,
    start: usize,
    mut visit: F,
) -> bool {
    if start >= edges.len() || edges.len() % 3 != 0 {
        return false;
    }
    #[cfg(verus_keep_ghost)]
    proof! {
        if consistent(edges@, vertices as int) {
            assert(consistent_at(edges@, vertices as int, start as int));
        }
    }
    let vertex = edges[start].start_vert;
    if vertex < 0 || vertex as usize >= vertices {
        return false;
    }
    let mut i = start;
    let mut count = 0usize;
    #[cfg(verus_keep_ghost)]
    let mut seen = empty_seen();
    // Seen contains the edges we stepped FROM. Except for start, each
    // has its unique predecessor in seen. Thus the next edge can only
    // repeat at start, because its predecessor i is still outside seen.
    // The set is proof-only. The executable walk uses constant space.
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            edges.len() % 3 == 0, start < edges.len(), i < edges.len(),
            0 <= vertex < vertices, edges@[i as int].start_vert == vertex,
            count < edges.len(), count == seen@.len(), !seen@.contains(i as int),
            i == start || seen@.contains(predecessor(edges@, i as int)),
            forall|k: int| #[trigger] seen@.contains(k) ==> 0 <= k < edges.len()
                && (k == start || seen@.contains(predecessor(edges@, k))),
            edges@[start as int].start_vert == vertex,
            forall|j: usize| j < edges.len() && edges@[j as int].start_vert == vertex
                ==> #[trigger] visit.requires((j,)),
        decreases edges.len() - count
    ))]
    while count < edges.len() {
        let n = match step(edges, vertices, i) {
            Some(n) => n,
            None => return false,
        };
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(n < edges.len() && edges@[n as int].start_vert == vertex);
            assert(n == start || (n != i && !seen@.contains(n as int)));
        }
        visit(n);
        if n == start {
            return true;
        }
        #[cfg(verus_keep_ghost)]
        proof! {
            // The freshly discovered n witnesses that the enlarged
            // set is still strictly smaller than the half-edge buffer.
            seen@ = seen@.insert(i as int);
            lemma_int_range(0, edges@.len() as int);
            let all = set_int_range(0, edges@.len() as int);
            seen@.lemma_subset_not_in_lt(all, n as int);
        }
        i = n;
        count += 1;
    }
    false
}
