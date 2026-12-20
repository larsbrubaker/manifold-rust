// Standalone proof root. Verus reads exactly the module compiled by types.rs.
// Expression attributes let the loop carry its invariant only during verification.
#![feature(proc_macro_hygiene)]
#[path="../src/bracket.rs"]
mod bracket;
#[path="../src/region.rs"]
mod region;
#[path="../src/output_ranges.rs"]
mod output_ranges;
#[path = "../src/halfedge.rs"]
mod halfedge;
#[path = "../src/import_indices.rs"]
mod import_indices;
#[path = "../src/mirror.rs"]
mod mirror;
#[path = "../src/reindex.rs"]
mod reindex;
#[path = "../src/orbit.rs"]
mod orbit;
#[path = "../src/strict.rs"]
mod strict;
#[path = "../src/robust/section.rs"]
mod section;
#[path = "../src/tangent_indices.rs"]
mod tangent_indices;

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

fn check_reciprocity(edges: &[Halfedge], vertices: usize, i: usize)
    requires i < edges.len(), edges@[i as int].start_vert >= 0,
{
    if consistent_halfedges(edges, vertices) {
        assert(consistent_at(edges@, vertices as int, i as int));
        let n = triangle_next(i, edges.len());
        let m = triangle_next(n, edges.len());
        assert(consistent_at(edges@, vertices as int, n as int));
        assert(consistent_at(edges@, vertices as int, m as int));
        let a = edges[i].start_vert;
        let b = edges[n].start_vert;
        let c = edges[m].start_vert;
        assert(a != b && b != c && c != a);
        assert(edges@[m as int].end_vert == a);
        assert(edges@[i as int].end_vert == edges@[n as int].start_vert);
        assert(0 <= edges@[i as int].start_vert < vertices);
        assert(0 <= edges@[i as int].end_vert < vertices);
        let p = edges[i].paired_halfedge as usize;
        let back = edges[p].paired_halfedge;
        assert(back == i);
    }
}

fn accept_index(_i: usize) {}

fn validated_orbit_closes(edges: &[Halfedge], vertices: usize, start: usize)
    requires start < edges.len(), edges@[start as int].start_vert >= 0,
{
    if consistent_halfedges(edges, vertices) {
        let closed = orbit::walk(edges, vertices, start, accept_index);
        assert(closed.is_some());
    }
}

// A strict vertex cannot have a closed subfan omitting another outgoing edge.
fn check_single_fan(edges: &[Halfedge], vertices: usize, start: usize, degree: usize)
    requires
        start < edges.len(), edges@[start as int].start_vert >= 0,
        degree == orbit::outgoing(edges@, start as int).len(),
{
    if consistent_halfedges(edges, vertices)
        && orbit::single_fan(edges, vertices, start, degree)
    {
        assert forall|s: Set<int>| #[trigger] orbit::closed(edges@, start as int, s)
            implies orbit::outgoing(edges@, start as int).subset_of(s) by {}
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

// Verify the entire decision in both directions at the call site, with
// arbitrary buffers, and derive properties that applications care about.
fn check_strict(edges: &[Halfedge], vertices: usize, i: usize, j: usize)
{
    let ok = strict::strict_manifold(edges, vertices);
    assert(ok == strict::strict(edges@, vertices as int));
    if ok && i < edges.len() && j < edges.len() && edges[i].start_vert >= 0 {
        assert(strict::strict_at(edges@, i as int));
        assert(consistent_at(edges@, vertices as int, i as int));
        assert(orbit::fan(edges@, i as int, orbit::outgoing(edges@, i as int)));
        let p = edges[i].paired_halfedge as usize;
        assert(p != i);
        assert(strict::strict_at(edges@, p as int));
        // No third occurrence of either orientation of this undirected edge.
        assert((edges@[j as int].start_vert == edges@[i as int].start_vert
             && edges@[j as int].end_vert == edges@[i as int].end_vert) ==> j == i);
        assert((edges@[j as int].start_vert == edges@[i as int].end_vert
             && edges@[j as int].end_vert == edges@[i as int].start_vert) ==> j == p);
    }
}
}

verus! {
fn full_width_indices(ids:&[u64], n:usize)
    requires n <= i32::MAX,
{
    let widen = |x:u64| -> (r:u64) ensures r == x { x };
    assert(import_indices::conversion(widen));
    let ok = import_indices::bounded(ids,n,widen);
    assert(ok == (forall|i:int| 0 <= i < ids.len() ==> #[trigger] ids@[i] < n)) by {
        assert forall|i:int| 0 <= i < ids.len() implies
            import_indices::value(widen,#[trigger] ids@[i]) == ids@[i] by {
            let x=ids@[i];
            assert(widen.ensures((x,),x));
        }
    }
}

fn standard_indices(ids:&[u32], n:usize)
    requires n <= i32::MAX,
{
    let widen = |x:u32| -> (r:u64) ensures r == x { x as u64 };
    assert(import_indices::conversion(widen));
    let ok = import_indices::bounded(ids,n,widen);
    assert(ok == (forall|i:int| 0 <= i < ids.len() ==> #[trigger] ids@[i] < n)) by {
        assert forall|i:int| 0 <= i < ids.len() implies
            import_indices::value(widen,#[trigger] ids@[i]) == ids@[i] by {
            let x=ids@[i];
            assert(widen.ensures((x,),x as u64));
        }
    }
}
}

verus! {
fn reflect_twice(h:&[Halfedge], a:&mut [Halfedge], b:&mut [Halfedge], v:usize)
    requires mirror::within(h@), old(a)@.len()==h.len(),old(b)@.len()==h.len(),
    ensures final(b)@==h@, consistent(final(a)@,v as int)==consistent(h@,v as int),
{
    let ok=consistent_halfedges(h,v);
    mirror::flip(h,a);
    proof { mirror::preserves(h@,a@,v as int); }
    let reflected=consistent_halfedges(a,v);
    assert(reflected == ok);
    mirror::flip(a,b);
    assert(b@ =~= h@);
}
}
