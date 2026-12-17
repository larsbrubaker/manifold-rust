// Standalone proof root. Verus reads exactly the module compiled by types.rs.
// Expression attributes let the loop carry its invariant only during verification.
#![feature(proc_macro_hygiene)]
#[path = "../src/halfedge.rs"]
mod halfedge;

use halfedge::*;
use vstd::prelude::*;

verus! {
// Exercise the contracts as a caller would. Removing an annotation must
// break verification even when the production function still compiles.
fn triangle_cycle(i: i32)
    requires 0 <= i < 2147483646,
{
    let n = next_halfedge(i);
    let p = prev_halfedge(i);
    let nn = next_halfedge(n);
    let np = next_halfedge(p);
    let pn = prev_halfedge(n);
    assert(nn == p && np == i && pn == i);
}

fn check_reciprocity(edges: &[Halfedge], i: usize)
    requires i < edges.len(), edges@[i as int].start_vert >= 0,
{
    if consistent_halfedges(edges) {
        assert(consistent_at(edges@, i as int));
        let p = edges[i].paired_halfedge as usize;
        let back = edges[p].paired_halfedge;
        assert(back == i);
    }
}

fn check_update(edges: &mut [Halfedge], i: usize, j: usize)
    requires
        i < old(edges)@.len(), j < old(edges)@.len(),
        i <= i32::MAX, j <= i32::MAX,
{
    pair_up(edges, i, j);
    let a = edges[i].paired_halfedge;
    let b = edges[j].paired_halfedge;
    assert(a == j && b == i);
}
}
