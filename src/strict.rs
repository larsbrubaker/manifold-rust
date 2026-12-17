// Strict topology checks on sorted directed edges. Original indices distinguish
// coincident keys and let the walk follow the original half-edge array.
use super::halfedge::{consistent_halfedges, Halfedge};
use super::orbit::single_fan;
#[cfg(verus_keep_ghost)]
use super::{
    halfedge::{consistent, consistent_at},
    orbit::{closed, fan, outgoing, turn},
};
#[cfg(verus_keep_ghost)]
use vstd::{prelude::*, seq_lib::*, set_lib::*};

type Key = (i32, i32, usize);

#[cfg(verus_keep_ghost)]
verus! {
spec fn key(e: Seq<Halfedge>, i: int) -> Key {
    (e[i].start_vert, e[i].end_vert, i as usize)
}

spec fn ordered(s: Seq<Key>) -> bool {
    forall|i: int, j: int| #![trigger s[i], s[j]] 0 <= i < j < s.len() ==>
        (s[i].0 < s[j].0 || (s[i].0 == s[j].0 && s[i].1 <= s[j].1))
}

// A prefix contains one key per live edge, in any order. Removed
// triangles are never sorted and allocate no key storage.
spec fn covers(e: Seq<Halfedge>, s: Seq<Key>, end: int) -> bool {
    &&& s.no_duplicates()
    &&& forall|p: int| 0 <= p < s.len() ==> (#[trigger] s[p]).2 < end
        && s[p].0 >= 0 && s[p] == key(e, s[p].2 as int)
    &&& forall|i: int| 0 <= i < end && e[i].start_vert >= 0 ==> #[trigger] s.contains(key(e, i))
}

spec fn indexed(e: Seq<Halfedge>, s: Seq<Key>) -> bool {
    ordered(s) && covers(e, s, e.len() as int)
}

proof fn extend(e: Seq<Halfedge>, s: Seq<Key>, i: int)
    requires covers(e, s, i), 0 <= i < e.len() <= usize::MAX, e[i].start_vert >= 0,
    ensures covers(e, s.push(key(e, i)), i + 1),
{
    let t = s.push(key(e, i));
    assert(t.no_duplicates());
    assert forall|j: int| 0 <= j < i + 1 && e[j].start_vert >= 0
        implies #[trigger] t.contains(key(e, j)) by {
        if j < i {
            assert(s.contains(key(e, j)));
            let p = choose|p: int| 0 <= p < s.len() && s[p] == key(e, j);
            assert(t[p] == key(e, j));
        } else {
            assert(t[s.len() as int] == key(e, j));
        }
    }
}

proof fn permutation(e: Seq<Halfedge>, a: Seq<Key>, s: Seq<Key>)
    requires
        covers(e, a, e.len() as int),
        a.to_multiset() == s.to_multiset(), ordered(s),
    ensures indexed(e, s),
{
    assert(a.no_duplicates());
    a.lemma_multiset_has_no_duplicates();
    s.lemma_multiset_has_no_duplicates_conv();
    assert forall|p: int| 0 <= p < s.len() implies (#[trigger] s[p]).2 < e.len()
        && s[p].0 >= 0 && s[p] == key(e, s[p].2 as int) by {
        to_multiset_contains(a, s[p]);
        to_multiset_contains(s, s[p]);
        assert(s.contains(s[p]));
        let i = choose|i: int| 0 <= i < a.len() && a[i] == s[p];
    }
    assert forall|i: int| 0 <= i < e.len() && e[i].start_vert >= 0 implies #[trigger] s.contains(key(e, i)) by {
        assert(a.contains(key(e, i)));
        to_multiset_contains(a, key(e, i));
        to_multiset_contains(s, key(e, i));
    }
}
}

#[cfg_attr(verus_keep_ghost, verus_spec(s => ensures indexed(edges@, s@)))]
fn sorted_edges(edges: &[Halfedge]) -> Vec<Key> {
    let mut s = Vec::new();
    let mut i = 0usize;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant i <= edges.len(), s@.len() <= i, covers(edges@, s@, i as int),
        decreases edges.len() - i
    ))]
    while i < edges.len() {
        if edges[i].start_vert >= 0 {
            #[cfg(verus_keep_ghost)]
            proof! { extend(edges@, s@, i as int); }
            s.push((edges[i].start_vert, edges[i].end_vert, i));
        }
        i += 1;
    }
    order(edges, &mut s);
    s
}

// Use vstd's slice sort contract for the standard tuple ordering.
// Sorting preserves multiplicity, even for repeated directed edges.
#[cfg_attr(verus_keep_ghost, verus_spec(
    requires covers(_edges@, old(s)@, _edges@.len() as int),
    ensures indexed(_edges@, final(s)@),
))]
fn order(_edges: &[Halfedge], s: &mut [Key]) {
    s.sort_unstable();
    #[cfg(verus_keep_ghost)]
    proof! {
        permutation(_edges@, old(s)@, s@);
    }
}

#[cfg(verus_keep_ghost)]
verus! {
spec fn boundary(s: Seq<Key>, p: int) -> bool {
    0 <= p <= s.len() && (p == 0 || p == s.len() || s[p - 1].0 < s[p].0)
}

spec fn group(s: Seq<Key>, a: int, b: int) -> bool {
    &&& boundary(s, a) && a < b && boundary(s, b)
    &&& forall|j: int| 0 <= j < s.len() ==> ((#[trigger] s[j]).0 == s[a].0 <==> a <= j < b)
}

proof fn delimit(s: Seq<Key>, a: int, b: int)
    requires ordered(s), boundary(s, a), a < b <= s.len(),
        s[b - 1].0 == s[a].0, b == s.len() || s[b].0 != s[a].0,
    ensures group(s, a, b),
{
    assert forall|j: int| 0 <= j < s.len() implies ((#[trigger] s[j]).0 == s[a].0 <==> a <= j < b) by {
        if j < a { assert(s[j].0 <= s[a - 1].0); }
        if j >= b { assert(s[j].0 >= s[b].0); }
    }
}

// Project a sorted interval back to input indices. Distinct keys make
// this an injection, and coverage makes it onto the outgoing edge set.
proof fn degree(e: Seq<Halfedge>, s: Seq<Key>, a: int, b: int)
    requires indexed(e, s), group(s, a, b), e.len() <= usize::MAX,
    ensures outgoing(e, s[a].2 as int).len() == b - a,
{
    let r = set_int_range(a, b);
    let f = |p: int| s[p].2 as int;
    let all = outgoing(e, s[a].2 as int);
    lemma_int_range(a, b);
    lemma_int_range(0, e.len() as int);
    assert(r.injective_on(f));
    assert forall|i: int| #[trigger] all.contains(i) implies r.map(f).contains(i) by {
        assert(s.contains(key(e, i)));
        let p = choose|p: int| 0 <= p < s.len() && s[p] == key(e, i);
        assert(r.contains(p) && f(p) == i);
    }
    assert(r.map(f) =~= all);
    lemma_map_size(r, all, f);
}
}

#[cfg_attr(verus_keep_ghost, verus_spec(b =>
    requires ordered(s@), boundary(s@, a as int), a < s.len(),
    ensures group(s@, a as int, b as int),
))]
fn group_end(s: &[Key], a: usize) -> usize {
    let mut b = a + 1;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant a < b <= s.len(), s@[b - 1].0 == s@[a as int].0,
        decreases s.len() - b
    ))]
    while b < s.len() && s[b].0 == s[a].0 {
        b += 1;
    }
    #[cfg(verus_keep_ghost)]
    proof! { delimit(s@, a as int, b as int); }
    b
}

#[cfg(verus_keep_ghost)]
verus! {
proof fn same_turn(e: Seq<Halfedge>, vertices: int, i: int, j: int)
    requires consistent(e, vertices), 0 <= i < e.len(), 0 <= j < e.len(),
        e[i].start_vert >= 0, e[j].start_vert >= 0, turn(e, i) == turn(e, j),
    ensures i == j,
{
    assert(consistent_at(e, vertices, i));
    assert(consistent_at(e, vertices, j));
    assert(e[i].paired_halfedge == e[j].paired_halfedge);
}

// A finite closed subfan cannot receive an edge from outside. Otherwise
// its own edges plus the incoming one would inject into a smaller set.
proof fn no_entry(e: Seq<Halfedge>, vertices: int, root: int, s: Set<int>, i: int)
    requires consistent(e, vertices), 0 <= root < e.len(), e[root].start_vert >= 0,
        closed(e, root, s), 0 <= i < e.len(), e[i].start_vert >= 0,
        s.contains(turn(e, i)),
    ensures s.contains(i),
{
    if !s.contains(i) {
        let more = s.insert(i);
        let f = |j: int| turn(e, j);
        assert forall|x: int, y: int| more.contains(x) && more.contains(y)
            && f(x) == f(y) implies x == y by {
            same_turn(e, vertices, x, y);
        }
        assert(more.map(f).subset_of(s));
        lemma_map_size(more, more.map(f), f);
        lemma_len_subset(more.map(f), s);
    }
}

// One representative suffices. Any closed subset containing another
// outgoing edge must contain the representative or its complement would
// be a smaller closed set containing the representative.
proof fn reroot(e: Seq<Halfedge>, vertices: int, i: int, j: int)
    requires consistent(e, vertices), 0 <= i < e.len(), 0 <= j < e.len(),
        e[i].start_vert >= 0, e[i].start_vert == e[j].start_vert,
        fan(e, i, outgoing(e, i)),
    ensures fan(e, j, outgoing(e, j)),
{
    let all = outgoing(e, i);
    lemma_int_range(0, e.len() as int);
    assert(outgoing(e, j) =~= all);
    assert(closed(e, j, all));
    assert forall|s: Set<int>| #[trigger] closed(e, j, s) implies all.subset_of(s) by {
        if !s.contains(i) {
            let rest = all.difference(s);
            assert forall|x: int| #[trigger] rest.contains(x) implies
                0 <= x < e.len() && e[x].start_vert == e[i].start_vert &&
                rest.contains(turn(e, x)) by {
                if s.contains(turn(e, x)) { no_entry(e, vertices, j, s, x); }
            }
            assert(closed(e, i, rest));
            assert(all.subset_of(rest));
            assert(all.contains(j));
        }
        assert(closed(e, i, s));
    }
}
}

#[cfg(verus_keep_ghost)]
verus! {
spec fn distinct(s: Seq<Key>, a: int, b: int) -> bool {
    forall|p: int, q: int| #![trigger s[p], s[q]] a <= p < q < b ==> s[p].1 < s[q].1
}

// State the public contract over the original input. No sorted keys,
// group counts or choice of representative occur in the definition.
pub(crate) open spec fn strict_at(e: Seq<Halfedge>, i: int) -> bool {
    e[i].start_vert < 0 || (
        fan(e, i, outgoing(e, i)) &&
        forall|j: int| 0 <= j < e.len() && (#[trigger] e[j]).start_vert == e[i].start_vert
            && e[j].end_vert == e[i].end_vert ==> j == i)
}

pub(crate) open spec fn strict(e: Seq<Halfedge>, vertices: int) -> bool {
    consistent(e, vertices) &&
    forall|i: int| 0 <= i < e.len() ==> strict_at(e, i)
}

spec fn checked(e: Seq<Halfedge>, s: Seq<Key>, a: int, b: int) -> bool {
    forall|p: int| a <= p < b ==> strict_at(e, (#[trigger] s[p]).2 as int)
}

// Transfer the adjacent-key checks to the original buffer, in both
// directions. A duplicate would have to occur inside this exact group.
proof fn accepted(e: Seq<Halfedge>, vertices: int, s: Seq<Key>, a: int, b: int)
    requires consistent(e, vertices), indexed(e, s), group(s, a, b), e.len() <= usize::MAX,
        distinct(s, a, b), fan(e, s[a].2 as int, outgoing(e, s[a].2 as int)),
    ensures checked(e, s, a, b),
{
    assert forall|p: int| a <= p < b implies strict_at(e,(#[trigger] s[p]).2 as int) by {
        let i = s[p].2 as int;
        reroot(e, vertices, s[a].2 as int, i);
        assert forall|j: int| 0 <= j < e.len() && (#[trigger] e[j]).start_vert == e[i].start_vert
            && e[j].end_vert == e[i].end_vert implies j == i by {
            assert(s.contains(key(e, j)));
            let q = choose|q: int| 0 <= q < s.len() && s[q] == key(e, j);
            assert(a <= q < b);
            assert(q == p);
        }
    }
}

proof fn required(e: Seq<Halfedge>, vertices: int, s: Seq<Key>, a: int, b: int)
    requires strict(e, vertices), indexed(e, s), group(s, a, b), s[a].0 >= 0,
    ensures distinct(s, a, b), fan(e, s[a].2 as int, outgoing(e, s[a].2 as int)),
{
    assert(strict_at(e, s[a].2 as int));
    assert forall|p: int, q: int| #![trigger s[p], s[q]] a <= p < q < b implies s[p].1 < s[q].1 by {
        let i = s[p].2 as int;
        let j = s[q].2 as int;
        assert(strict_at(e, i));
        assert(s[p] != s[q]);
        assert(e[i].start_vert == e[j].start_vert);
    }
}

proof fn finish(e: Seq<Halfedge>, vertices: int, s: Seq<Key>)
    requires consistent(e, vertices), indexed(e, s), checked(e, s, 0, s.len() as int),
        e.len() <= usize::MAX,
    ensures strict(e, vertices),
{
    assert forall|i: int| 0 <= i < e.len() implies strict_at(e, i) by {
        if e[i].start_vert >= 0 {
            assert(s.contains(key(e, i)));
            let p = choose|p: int| 0 <= p < s.len() && s[p] == key(e, i);
            assert(strict_at(e, s[p].2 as int));
        }
    }
}
}

#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    requires ordered(s@), group(s@, a as int, b as int),
    ensures ok == distinct(s@, a as int, b as int),
))]
fn distinct_destinations(s: &[Key], a: usize, b: usize) -> bool {
    let mut p = a + 1;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant a < p <= b <= s.len(), ordered(s@), group(s@, a as int, b as int),
            distinct(s@, a as int, p as int),
        decreases b - p
    ))]
    while p < b {
        if s[p - 1].1 == s[p].1 {
            return false;
        }
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(s@[p - 1].1 < s@[p as int].1);
            assert forall|j: int| a <= j < p implies (#[trigger] s@[j]).1 < s@[p as int].1 by {
                assert(s@[j].1 <= s@[p - 1].1);
            }
        }
        p += 1;
    }
    true
}

/// Decide strict combinatorial manifoldness. Check the raw connectivity
/// first so every later walk is on a valid fan. After sorting, one walk
/// per used vertex keeps the total traversal work linear.
#[cfg_attr(verus_keep_ghost, verus_spec(ok =>
    ensures ok == strict(edges@, vertices as int),
))]
pub(crate) fn strict_manifold(edges: &[Halfedge], vertices: usize) -> bool {
    if !consistent_halfedges(edges, vertices) {
        return false;
    }
    #[cfg(verus_keep_ghost)]
    proof! { assert(edges@.len() == edges.len()); }
    let sorted = sorted_edges(edges);
    let mut a = 0usize;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            consistent(edges@, vertices as int), indexed(edges@, sorted@),
            edges@.len() <= usize::MAX,
            boundary(sorted@, a as int), checked(edges@, sorted@, 0, a as int),
        decreases sorted.len() - a
    ))]
    while a < sorted.len() {
        let b = group_end(&sorted, a);
        #[cfg(verus_keep_ghost)]
        proof! {
            degree(edges@, sorted@, a as int, b as int);
            if strict(edges@, vertices as int) {
                required(edges@, vertices as int, sorted@, a as int, b as int);
            }
        }
        if !distinct_destinations(&sorted, a, b) || !single_fan(edges, vertices, sorted[a].2, b - a)
        {
            return false;
        }
        #[cfg(verus_keep_ghost)]
        proof! { accepted(edges@, vertices as int, sorted@, a as int, b as int); }
        a = b;
    }
    #[cfg(verus_keep_ghost)]
    proof! { finish(edges@, vertices as int, sorted@); }
    true
}
