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

// A fan is the least set containing start closed under next(pair(i)).
pub(crate) open spec fn turn(edges: Seq<Halfedge>, i: int) -> int {
    successor(edges[i].paired_halfedge as int)
}

pub(crate) open spec fn closed(edges: Seq<Halfedge>, start: int, s: Set<int>) -> bool {
    s.contains(start)
    && forall|j: int| #[trigger] s.contains(j) ==> 0 <= j < edges.len()
        && edges[j].start_vert == edges[start].start_vert
        && s.contains(turn(edges, j))
}

pub(crate) open spec fn fan(edges: Seq<Halfedge>, start: int, s: Set<int>) -> bool {
    closed(edges, start, s)
    && forall|t: Set<int>| #[trigger] closed(edges, start, t) ==> s.subset_of(t)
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
        && edges@[start as int].start_vert >= 0 ==> done.is_some(),
        done matches Some(k) ==> (0 < k <= edges.len()
            && exists|s: Set<int>| #[trigger] fan(edges@, start as int, s) && s.len() == k),
))]
pub(crate) fn walk<F: FnMut(usize)>(
    edges: &[Halfedge],
    vertices: usize,
    start: usize,
    mut visit: F,
) -> Option<usize> {
    if start >= edges.len() || edges.len() % 3 != 0 {
        return None;
    }
    #[cfg(verus_keep_ghost)]
    proof! {
        if consistent(edges@, vertices as int) {
            assert(consistent_at(edges@, vertices as int, start as int));
        }
    }
    let vertex = edges[start].start_vert;
    if vertex < 0 || vertex as usize >= vertices {
        return None;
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
            i == start || seen@.contains(start as int),
            forall|t: Set<int>| #[trigger] closed(edges@, start as int, t) ==>
                seen@.subset_of(t) && t.contains(i as int),
            forall|k: int| #[trigger] seen@.contains(k) ==>
                edges@[k].start_vert == vertex &&
                (turn(edges@, k) == i || seen@.contains(turn(edges@, k))),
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
            None => return None,
        };
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(n < edges.len() && edges@[n as int].start_vert == vertex);
            assert(n == start || (n != i && !seen@.contains(n as int)));
        }
        visit(n);
        if n == start {
            #[cfg(verus_keep_ghost)]
            proof! {
                let s = seen@.insert(i as int);
                assert(closed(edges@, start as int, s));
                assert(fan(edges@, start as int, s));
                assert(s.len() == count + 1);
            }
            return Some(count + 1);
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
    None
}

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn outgoing(edges: Seq<Halfedge>, start: int) -> Set<int> {
    set_int_range(0, edges.len() as int).filter(
        |j: int| edges[j].start_vert == edges[start].start_vert)
}

proof fn degree_characterizes_fan(edges: Seq<Halfedge>, start: int, s: Set<int>)
    requires fan(edges, start, s),
    ensures (s.len() == outgoing(edges, start).len()) == fan(edges, start, outgoing(edges, start)),
{
    let all = outgoing(edges, start);
    lemma_int_range(0, edges.len() as int);
    assert(s.subset_of(all));
    if s.len() == all.len() {
        assert forall|j: int| all.contains(j) implies s.contains(j) by {
            if !s.contains(j) {
                s.lemma_subset_not_in_lt(all, j);
            }
        }
        assert(s =~= all);
    } else if fan(edges, start, all) {
        assert(all.subset_of(s));
        assert(s =~= all);
    }
}
}

#[cfg_attr(verus_keep_ghost, verus_verify)]
fn ignore_index(_i: usize) {}

/// Given the outgoing edge count from the sorted vertex group, does one
/// closed walk cover the whole group? No second visited array is needed.
#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    requires
        consistent(edges@, vertices as int),
        start < edges.len(), edges@[start as int].start_vert >= 0,
        degree == outgoing(edges@, start as int).len(),
    ensures ok == fan(edges@, start as int, outgoing(edges@, start as int)),
))]
pub(crate) fn single_fan(edges: &[Halfedge], vertices: usize, start: usize, degree: usize) -> bool {
    match walk(edges, vertices, start, ignore_index) {
        Some(k) => {
            #[cfg(verus_keep_ghost)]
            proof! {
                let s = choose|s: Set<int>| #[trigger] fan(edges@, start as int, s) && s.len() == k;
                degree_characterizes_fan(edges@, start as int, s);
            }
            k == degree
        }
        None => false,
    }
}
