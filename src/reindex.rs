//! Index maps used by the Morton sort. Selection may drop whole components.
//! A retained edge must still have its reverse for connectivity to survive.
use super::halfedge::Halfedge;
#[cfg(verus_keep_ghost)]
use super::halfedge::{consistent, consistent_at, successor};
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires ids.len() <= i32::MAX,
        forall|i:int| 0 <= i < ids.len() ==> 0 <= (#[trigger] ids@[i]) < n,
        forall|i:int,j:int| 0 <= i < j < ids.len() ==> ids@[i] != ids@[j],
    ensures r.len()==n,
        forall|i:int| 0 <= i < ids.len() ==> #[trigger] r@[ids@[i] as int] == i,
        forall|j:int| 0 <= j < n ==> #[trigger] r@[j] == -1 ||
            (0 <= r@[j] < ids.len() && ids@[r@[j] as int] == j),
))]
pub(crate) fn faces(ids: &[usize], n: usize) -> Vec<i32> {
    assert!(ids.len() <= i32::MAX as usize);
    let mut r = vec![-1i32; n];
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant i<=ids.len()<=i32::MAX, r.len()==n,
            forall|a:int| 0 <= a < ids.len() ==> 0 <= (#[trigger] ids@[a]) < n,
            forall|a:int,b:int| 0 <= a < b < ids.len() ==> ids@[a] != ids@[b],
            forall|a:int| 0 <= a < i ==> #[trigger] r@[ids@[a] as int] == a,
            forall|j:int| 0 <= j < n ==> #[trigger] r@[j] == -1 ||
                (0 <= r@[j] < i && ids@[r@[j] as int] == j),
        decreases ids.len()-i
    ))]
    while i < ids.len() {
        r[ids[i] as usize] = i as i32;
        i += 1;
    }
    r
}

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires ids.len() <= i32::MAX,
        forall|i:int| 0 <= i < ids.len() ==> 0 <= (#[trigger] ids@[i]) < n,
        forall|i:int,j:int| 0 <= i < j < ids.len() ==> ids@[i] != ids@[j],
    ensures r.len()==n,
        forall|i:int| 0 <= i < ids.len() ==> #[trigger] r@[ids@[i] as int] == i,
        forall|j:int| 0 <= j < n ==> #[trigger] r@[j] == -1 ||
            (0 <= r@[j] < ids.len() && ids@[r@[j] as int] == j),
))]
pub(crate) fn vertices(ids: &[i32], n: usize) -> Vec<i32> {
    assert!(ids.len() <= i32::MAX as usize);
    let mut r = vec![-1i32; n];
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant i<=ids.len()<=i32::MAX, r.len()==n,
            forall|a:int| 0 <= a < ids.len() ==> 0 <= (#[trigger] ids@[a]) < n,
            forall|a:int,b:int| 0 <= a < b < ids.len() ==> ids@[a] != ids@[b],
            forall|a:int| 0 <= a < i ==> #[trigger] r@[ids@[a] as int] == a,
            forall|j:int| 0 <= j < n ==> #[trigger] r@[j] == -1 ||
                (0 <= r@[j] < i && ids@[r@[j] as int] == j),
        decreases ids.len()-i
    ))]
    while i < ids.len() {
        r[ids[i] as usize] = i as i32;
        i += 1;
    }
    r
}

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires i/3 < ids.len(), forall|j:int| 0<=j<ids.len() ==> 3*(#[trigger] ids@[j])+2<=usize::MAX,
    ensures r == 3*ids@[i as int/3]+i%3,
))]
pub(crate) fn source(ids: &[usize], i: usize) -> usize {
    3 * ids[i / 3] + i % 3
}

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires e.paired_halfedge >= 0 ==> e.paired_halfedge/3 < map.len(),
        forall|j:int| 0 <= j < map.len() ==> -1 <= (#[trigger] map@[j]) && 3*map@[j]+2 <= i32::MAX,
    ensures r.start_vert==e.start_vert, r.end_vert==e.end_vert, r.prop_vert==e.prop_vert,
        e.paired_halfedge < 0 ==> r.paired_halfedge==e.paired_halfedge,
        e.paired_halfedge >= 0 ==> r.paired_halfedge==3*map@[e.paired_halfedge/3]+e.paired_halfedge%3,
))]
pub(crate) fn relocate(mut e: Halfedge, map: &[i32]) -> Halfedge {
    let p = e.paired_halfedge;
    if p >= 0 {
        e.paired_halfedge = 3 * map[(p / 3) as usize] + p % 3;
    }
    e
}

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn old_slot(ids:Seq<usize>,i:int)->int {
    3*ids[i/3]+i%3
}

// The parallel gather applies source and relocate independently per slot.
// Selection must be closed under pairing (e.g. dropping a whole component).
pub(crate) proof fn gathered(h:Seq<Halfedge>,g:Seq<Halfedge>,v:int,ids:Seq<usize>,map:Seq<i32>)
    requires consistent(h,v), g.len()==3*ids.len(), h.len()==3*map.len(),
        forall|f:int| 0<=f<ids.len() ==> #[trigger] ids[f]<map.len() && map[ids[f] as int]==f,
        forall|f:int| 0<=f<map.len() ==> #[trigger] map[f]==-1 ||
            (0<=map[f]<ids.len() && ids[map[f] as int]==f),
        forall|i:int| 0<=i<g.len() ==> {
            let e=h[old_slot(ids,i)];
            let p=e.paired_halfedge as int;
            let r=#[trigger] g[i];
            &&& r.start_vert==e.start_vert
            &&& r.end_vert==e.end_vert
            &&& r.prop_vert==e.prop_vert
            &&& if p<0 {r.paired_halfedge==p} else {map[p/3]>=0 && r.paired_halfedge==3*map[p/3]+p%3}
        },
    ensures consistent(g,v),
{
    assert forall|i:int| 0<=i<g.len() implies consistent_at(g,v,i) by {
        let a=old_slot(ids,i);
        assert(0<=a<h.len());
        assert(consistent_at(h,v,a));
        assert(0<=successor(i)<g.len());
        assert(old_slot(ids,successor(i))==successor(a));
        let p=h[a].paired_halfedge as int;
        if p>=0 {
            let q=g[i].paired_halfedge as int;
            assert(0<=q<g.len());
            assert(old_slot(ids,q)==p);
            assert(g[q].paired_halfedge==i);
        }
    }
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires e.start_vert>=0 ==> (e.start_vert<map.len() && 0<=e.end_vert<map.len()),
    ensures r.paired_halfedge==e.paired_halfedge,
        e.start_vert<0 ==> r==e,
        e.start_vert>=0 ==> (r.start_vert==map@[e.start_vert as int] && r.end_vert==map@[e.end_vert as int]
            && r.prop_vert==(if props {e.prop_vert} else {r.start_vert})),
))]
pub(crate) fn rename(mut e: Halfedge, map: &[i32], props: bool) -> Halfedge {
    if e.start_vert >= 0 {
        e.start_vert = map[e.start_vert as usize];
        e.end_vert = map[e.end_vert as usize];
        if !props {
            e.prop_vert = e.start_vert;
        }
    }
    e
}

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) proof fn renamed(h:Seq<Halfedge>,g:Seq<Halfedge>,ids:Seq<i32>,map:Seq<i32>)
    requires consistent(h,map.len() as int), g.len()==h.len(),
        forall|v:int| 0<=v<map.len() ==> #[trigger] map[v]==-1 ||
            (0<=map[v]<ids.len() && ids[map[v] as int]==v),
        forall|i:int| 0<=i<h.len() ==> {
            let e=h[i];
            let r=#[trigger] g[i];
            &&& r.paired_halfedge==e.paired_halfedge
            &&& if e.start_vert<0 {r==e} else {
                r.start_vert==map[e.start_vert as int] && r.end_vert==map[e.end_vert as int]
                && r.start_vert>=0 && r.end_vert>=0
            }
        },
    ensures consistent(g,ids.len() as int),
{
    assert forall|i:int| 0<=i<g.len() implies consistent_at(g,ids.len() as int,i) by {
        assert(consistent_at(h,map.len() as int,i));
        assert(0<=successor(i)<g.len());
        if h[i].start_vert>=0 {
            let p=h[i].paired_halfedge as int;
            assert(g[p].paired_halfedge==i);
            assert(ids[g[i].start_vert as int]==h[i].start_vert);
            assert(ids[g[i].end_vert as int]==h[i].end_vert);
        }
    }
}
}

// Prefix ranks give distinct, ordered destinations for live property rows.
// The extra entry counts all retained rows, even when the mask is empty.
#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires keep.len()<usize::MAX, keep.len()<=i32::MAX,
    ensures r.len()==keep.len()+1, r@[0]==0,
        0<=r@[keep.len() as int]<=keep.len(),
        forall|i:int| 0<=i<keep.len() ==> #[trigger] r@[i+1] == r@[i]+(if keep@[i] {1int} else {0int}),
        forall|i:int,j:int| 0<=i<j<=keep.len() && keep@[i] ==> 0<= (#[trigger] r@[i]) < (#[trigger] r@[j]),
))]
pub(crate) fn ranks(keep: &[bool]) -> Vec<i32> {
    assert!(keep.len() <= i32::MAX as usize);
    let mut r = vec![0i32; keep.len() + 1];
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant i<=keep.len()<=i32::MAX, r.len()==keep.len()+1, r@[0]==0,
            0<=r@[i as int]<=i,
            forall|a:int| 0<=a<i ==> #[trigger] r@[a+1] == r@[a]+(if keep@[a] {1int} else {0int}),
            forall|a:int,b:int| 0<=a<b<=i && keep@[a] ==> 0<= (#[trigger] r@[a]) < (#[trigger] r@[b]),
        decreases keep.len()-i
    ))]
    while i < keep.len() {
        let next = r[i] + if keep[i] { 1 } else { 0 };
        r[i + 1] = next;
        i += 1;
    }
    r
}
