//! Reverse every triangle after a reflection. Edges reverse in slots
//! 2,1,0. Properties belong to their start corners and follow 0,2,1.
use super::halfedge::Halfedge;
#[cfg(verus_keep_ghost)]
use super::halfedge::{consistent, consistent_at, successor};
#[cfg(verus_keep_ghost)]
use vstd::prelude::*;

#[cfg(verus_keep_ghost)]
verus! {
pub(crate) open spec fn slot(i:int) -> int { 3*(i/3)+2-i%3 }
pub(crate) open spec fn property(i:int) -> int { successor(slot(i)) }
pub(crate) open spec fn pair(p:i32) -> i32 {
    if p<0 {p} else {slot(p as int) as i32}
}

pub(crate) open spec fn reversed(h:Seq<Halfedge>,i:int) -> Halfedge {
    let e=h[slot(i)];
    Halfedge {
        start_vert:e.end_vert, end_vert:e.start_vert,
        paired_halfedge:pair(e.paired_halfedge),
        prop_vert:h[property(i)].prop_vert,
    }
}

pub(crate) open spec fn within(h:Seq<Halfedge>) -> bool {
    h.len()%3 == 0 && h.len() <= i32::MAX
    && forall|i:int| 0 <= i < h.len() ==> (#[trigger] h[i]).paired_halfedge < h.len()
}

pub(crate) open spec fn flipped(h:Seq<Halfedge>,g:Seq<Halfedge>) -> bool {
    g.len() == h.len() && forall|i:int| 0 <= i < g.len() ==> #[trigger] g[i] == reversed(h,i)
}

pub(crate) proof fn mirror_index(i:int,n:int)
    requires 0 <= i < n, n%3==0,
    ensures 0 <= slot(i) < n, slot(slot(i)) == i, slot(i)/3 == i/3,
        0 <= property(i) < n, property(property(i)) == i,
        0 <= successor(i) < n, successor(slot(successor(i))) == slot(i),
{}

proof fn valid_pair(p:i32,n:int)
    requires p < n <= i32::MAX, n%3 == 0,
    ensures pair(p) < n, pair(pair(p)) == p,
        p>=0 ==> pair(p) == slot(p as int),
{
    if p>=0 { mirror_index(p as int,n); }
}

proof fn restored(h:Seq<Halfedge>, g:Seq<Halfedge>, i:int)
    requires within(h), flipped(h,g), 0 <= i < h.len(),
    ensures reversed(g,i)==h[i], g[i].paired_halfedge < g.len(),
{
    mirror_index(i,h.len() as int);
    valid_pair(h[i].paired_halfedge,h.len() as int);
    valid_pair(h[slot(i)].paired_halfedge,h.len() as int);
}

proof fn remains_connected(h:Seq<Halfedge>,g:Seq<Halfedge>,v:int,i:int)
    requires within(h), flipped(h,g), consistent(h,v), 0 <= i < h.len(),
    ensures consistent_at(g,v,i),
{
    let n=h.len() as int;
    let j=slot(i);
    mirror_index(i,n);
    mirror_index(successor(i),n);
    let k=slot(successor(i));
    assert(consistent_at(h,v,j));
    assert(consistent_at(h,v,k));
    if h[j].start_vert>=0 {
        // A removed predecessor would force all three slots to be
        // removed. The classifier allows only entire removed triangles.
        mirror_index(j,n);
        assert(consistent_at(h,v,successor(j)));
        assert(h[successor(j)].start_vert>=0);
        assert(successor(successor(j))==k);
        assert(h[k].start_vert>=0);
        let p=h[j].paired_halfedge;
        valid_pair(p,n);
        mirror_index(p as int,n);
        assert(consistent_at(h,v,p as int));
        assert(g[slot(p as int)] == reversed(h,slot(p as int)));
    }
}

pub(crate) proof fn preserves(h:Seq<Halfedge>,g:Seq<Halfedge>,v:int)
    requires within(h), flipped(h,g),
    ensures within(g), flipped(g,h), consistent(h,v)==consistent(g,v),
{
    assert forall|i:int| 0 <= i < g.len() implies (#[trigger] g[i]).paired_halfedge < g.len() by {
        restored(h,g,i);
    }
    assert forall|i:int| 0 <= i < h.len() implies #[trigger] h[i] == reversed(g,i) by {
        restored(h,g,i);
    }
    if consistent(h,v) {
        assert forall|i:int| 0 <= i < g.len() implies consistent_at(g,v,i) by {
            remains_connected(h,g,v,i);
        }
    }
    if consistent(g,v) {
        assert forall|i:int| 0 <= i < h.len() implies consistent_at(h,v,i) by {
            remains_connected(g,h,v,i);
        }
    }
}
}

#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires i < n, n%3 == 0,
    ensures r < n, r == slot(i as int),
))]
pub(crate) fn reflected(i: usize, n: usize) -> usize {
    debug_assert!(i < n && n % 3 == 0);
    3 * (i / 3) + (2 - i % 3)
}

#[cfg_attr(verus_keep_ghost,verus_spec(
    requires within(src@), old(dst)@.len()==src.len(),
    ensures flipped(src@,final(dst)@),
))]
pub(crate) fn flip(src: &[Halfedge], dst: &mut [Halfedge]) {
    let mut i = 0;
    #[cfg_attr(verus_keep_ghost,verus_spec(
        invariant within(src@), i <= dst.len()==src.len(),
            forall|j:int| 0 <= j < i ==> #[trigger] dst@[j] == reversed(src@,j),
        decreases src.len()-i
    ))]
    while i < src.len() {
        let j = reflected(i, src.len());
        let corner = super::halfedge::triangle_next(j, src.len());
        let h = src[j];
        let p = h.paired_halfedge;
        dst[i] = Halfedge {
            start_vert: h.end_vert,
            end_vert: h.start_vert,
            paired_halfedge: if p < 0 {
                p
            } else {
                reflected(p as usize, src.len()) as i32
            },
            prop_vert: src[corner].prop_vert,
        };
        i += 1;
    }
}

/// A reversed edge uses the old opposite edge's tangent.
#[cfg_attr(verus_keep_ghost,verus_spec(r =>
    requires within(src@), i < src.len(), src@[slot(i as int)].paired_halfedge >= 0,
    ensures r < src.len(), r == src@[slot(i as int)].paired_halfedge,
))]
pub(crate) fn tangent(src: &[Halfedge], i: usize) -> usize {
    src[reflected(i, src.len())].paired_halfedge as usize
}
