// boolean_flat_components.rs — the last clean-up of an exact-engine Boolean
// result (boolean_result_assemble.rs, `boolean_result_with_token_and_stage`):
// delete every connected component that lies flat within the clean-up
// lengths. It runs after `edge_op::simplify_topology` and before
// `remove_unreferenced_verts` / `sort_geometry`, which compact what it marks
// removed. Nothing else runs it: not mesh import, `Manifold::simplify` or
// `set_tolerance`, not the compose shortcut for disjoint Adds, and not the
// robust engine (`robust/assemble.rs`, which has its own clean-up). The CSG
// tree's n-ary union composes each set of pairwise-disjoint children without
// a Boolean (`compose_meshes`) and then unions the sets with `batch_boolean`,
// which runs the pass whenever there is more than one set; only a union whose
// children are all pairwise disjoint (one set), or a single child, is merely
// composed and skips it. Those bypassing paths can keep a component this pass
// would remove.
//
// Output change (manifold-sharp must mirror it; deliberately different from
// the C++, see below).
//
// What changed: a Boolean no longer returns closed, zero-volume, flat shells
// as components of its result. Before, such a shell came out as its own
// connected component (for example 4 triangles of area 2 and thickness 8e-17
// at an epsilon of 3e-12).
//
// Why: the exact kernel decides inclusion with exact predicates, so two
// surfaces that differ by a sub-tolerance wedge (one corner of a face moved
// by one ulp after earlier Booleans rounded it) are classified exactly as
// they are, and the wedge is kept: the raw result is a closed shell of zero
// thickness. No local pass can remove it. `simplify_topology` shrinks it to a
// few well-formed triangles and stops: its edges are far longer than the
// tolerance (short-edge collapse declines), its verts are not colinear on
// their face-group boundaries or touch a third group (colinear collapse
// declines), each triangle is well-formed in its own projection (degenerate
// swap declines), and `remove_if_folded` handles only two folded triangles.
// Collapsing it would move an old vertex by far more than epsilon. Whether a
// whole component has volume is a property of the component, so it is
// decided here, per component.
//
// Per-vert threshold. A Boolean may move an old vert (one of its operands'
// verts, index below `first_new_vert`) only by epsilon and a new vert (made
// by the intersection) by up to the tolerance, the rule `collapse_short_edges`
// and `collapse_edge` follow. This pass follows it too: old verts must lie
// within epsilon of the reference plane, new ones within the tolerance. So a
// part of an operand that the Boolean does not cut keeps all its old verts
// and cannot disappear because the other operand carries a large tolerance
// (`flat_sliver_tests::an_untouched_thin_part_survives_the_other_operands_tolerance`:
// a detached 1e-3 plate minus a far cube of tolerance 0.01 was deleted when
// every vert was held to the tolerance). New verts are held to the tolerance,
// not epsilon, although among double-precision results the census gap lies
// between about 1e-13 and 2x epsilon: single-precision inputs make thin
// slabs out of nearly coplanar f32 surfaces (in Havocglass8, slabs 1.5e-5
// thick against an f32 resolution of 1.66e-3 at that scale) whose thickness
// the intersection puts on new verts, artefacts of the same kind as the
// sub-tolerance edges the existing "no edge shorter than the tolerance"
// policy removes. When the result keeps no old vert at all
// (`first_new_vert == 0`) every vert is held to epsilon, as
// `collapse_short_edges` reads that case.
//
// "Epsilon" here is the result's epsilon, the larger of the two operands'
// (`boolean_result_with_token_and_stage` sets it before assembly), so an
// untouched detached part thinner than about that epsilon can still go. Such
// a part is already lost upstream of this pass: a 1e-4 plate in a Boolean
// with an operand 1e9 away (epsilon 1e-3) is lost with and without the pass
// (checked in review; no test pins it).
//
// "New" means a vert index at or above `first_new_vert`. That includes the
// copies of old verts that `simplify_topology` appends: `split_pinched_verts`
// and `form_loop` (called from `collapse_edge` and from the swap in
// `recursive_edge_swap`) push duplicates at the end of `vert_pos`. This is the
// convention `collapse_short_edges`, `collapse_colinear_edges` and
// `swap_degenerates` use, and it cannot reach an untouched input part: inputs
// have no pinched verts (import's `remove_degenerates` and every Boolean's
// `simplify_topology` run `split_pinched_verts`), and the collapses and swaps
// start only from edges with at least one new vert and spread only across
// shared edges, so they never reach a detached part with no new vert.
// manifold-sharp must not "correct" it to track the copies' origin.
//
// Plane computation. Coordinates may be of any finite magnitude, so nothing
// squares a coordinate-scale quantity twice: each edge vector is divided by
// its largest absolute component before the cross product (see `unit_max`).
// Safety rests on one fact: with any finite unit normal, a component that is
// not thin cannot pass the distance test, so a poor choice of reference
// triangle can only make the pass miss a flat component, never delete a real
// one. The dangerous outcome is an unusable normal read as "every vert at
// distance 0"; when the normal is unusable the component must be point-like
// to go.
//
// Evidence: a census over the whole release suite (22,432 exact-engine
// Boolean results) found 139 results in 12 tests with at least one component
// whose verts all lie within 1x the result's epsilon of the plane of its
// largest triangle (22 of exactly zero thickness), 143 at 2x and at 10x
// epsilon (the 4 more are precision tests built just over epsilon). Component
// thickness is either at most about 1e-13 or above 2x epsilon. With the rule
// below the pass removes 59 components in 13 pre-existing tests:
// `test_cpp_complex_sweep` 14, `test_cpp_minkowski_sum_translated_components`
// 8, `test_cpp_openscad_crash` 8, `test_cpp_havocglass8_bool` 7,
// `non_convex_pair_reports_its_exact_total_and_cancels_promptly` 6,
// `test_cpp_simplify` 4, `test_cpp_minkowski_difference_distributes_over_cutter_union`
// 4, `test_cpp_nonconvex_nonconvex_minkowski_difference` 2,
// `test_cpp_minkowski_difference_enclosing_non_convex_cutter` 2,
// `test_cpp_nonconvex_nonconvex_minkowski_sum` 1, `test_boolean_volumes` 1,
// `test_cpp_complex_boolean_volumes` 1 and the reproducer 1. The 44 from
// double-precision operands are at most 2.7e-15 thick. The 15 from
// single-precision OBJ imports (tolerance at the f32 floor, `set_epsilon`)
// all have their old verts at distance 0 and their thickness on new verts:
// `test_cpp_openscad_crash` (tolerance 2.6e-5, scale 217; 7 of thickness 0,
// one 3.7e-6) and `test_cpp_havocglass8_bool` (tolerance 1.7e-3, scale
// 13920; one 1.5e-13 thick of area 260, six 2.1e-7 to 1.55e-5 thick, area up
// to 3441, volume up to 0.0057). Reproducer:
// `flat_sliver_tests::box_minus_box_with_a_corner_one_ulp_inside_leaves_nothing`;
// also `manifold::tests::minkowski_operands::
// test_cpp_minkowski_difference_distributes_over_cutter_union`.
//
// Expected test values: no existing pin moved. Output that moved, each a
// shell removed, is pinned in `manifold_tests/flat_shell_pins.rs`:
// `test_cpp_simplify`'s union of two refined cubes 1976 -> 1928 triangles,
// 5 -> 1 components, area 10.24 -> 10, volume 2 unchanged;
// `test_cpp_havocglass8_bool` 198 -> 164 triangles, 9 -> 2 components,
// volume 2710898.00806 -> 2710897.99759 (the six thin slabs);
// `test_cpp_openscad_crash` 11772 -> 11734 triangles, 9 -> 1 components,
// volume +7e-8. The intersection of two touching cubes, a 4-triangle shell,
// is now empty with `NoError`
// (`flat_sliver_tests::intersection_of_touching_cubes_is_empty`).
//
// Cost: one flood fill and two linear scans; 7.4 ms on a 377k-triangle
// result (`examples/boolean_perf drill 1000`), under 0.02% of that run's
// Boolean time.
//
// Known limits: only detached components are removed. A sub-tolerance sliver
// still attached to real geometry (sharing an edge with it) is part of that
// component, whose largest triangle is real, and stays. A component whose
// reference normal is unusable (every triangle exactly degenerate, such as a
// long run of exactly colinear triangles) is removed only if it is
// point-like, so a long colinear one stays, as it did before this pass. A
// component with a non-finite vert stays.
//
// What manifold-sharp must mirror, exactly:
// - Placement: in the Boolean result assembly only, right after
//   `SimplifyTopology(firstNewVert)` (firstNewVert = nPV + nQV) and before
//   `RemoveUnreferencedVerts`.
// - Component: triangles connected through paired halfedges, over live
//   triangles only (a triangle whose first halfedge has `pairedHalfedge < 0`
//   is already removed). Components are numbered in order of their
//   lowest-index triangle; numbering does not reach the output.
// - Corners: v0, v1, v2 are the start verts of a triangle's halfedges 0, 1,
//   2. `maxAbs(v)` is the largest of |x|, |y|, |z| (NaN if any is NaN);
//   `unitMax(v)` is v / maxAbs(v), undefined unless 0 < maxAbs(v) < inf.
// - Reference triangle: the largest by `length(cross(e1, e2)) * m1 * m2`,
//   with e1 = unitMax(v1 - v0), m1 = maxAbs(v1 - v0), e2, m2 likewise for
//   v2 - v0; 0 if either edge is zero and both finite, NaN if either is
//   not finite. Ties go to the lowest triangle index (strict `>` while
//   scanning in ascending order from -1). A component with no triangle
//   above -1 (all NaN) is kept.
// - Normal: n = unitMax(cross(e1, e2)) / length(unitMax(cross(e1, e2))) of
//   the reference triangle; unusable if either edge or the cross product is
//   zero or not finite.
// - Threshold per vert index v: epsilon if firstNewVert == 0 or
//   v < firstNewVert, else the tolerance; both are the result's (the larger
//   of the operands'). The split is by index alone, so copies of old verts
//   that SimplifyTopology appends (SplitPinchedVerts, FormLoop) count as new,
//   as in CollapseShortEdges and CollapseColinearEdges; do not change that.
// - Flat, usable normal: `abs(dot(p - v0, n)) <= threshold` for every start
//   vert p of every triangle of the component (v0 of the reference
//   triangle). Unusable normal: `m * length((p - v0) / m) <= threshold` with
//   m = maxAbs(p - v0) (0 when m is 0). A NaN distance is not flat.
// - Removal: each halfedge of a flat component becomes
//   {startVert, endVert, pairedHalfedge, propVert} = {-1, -1, -1, -1}.
//
// Upstream: C++ manifold 4.0 avoids these slivers earlier, by treating values
// within tolerance as ties in the kernel's predicates. This port keeps its
// exact kernel and removes the flat shell afterwards instead.

use crate::impl_mesh::ManifoldImpl;
use crate::linalg::{cross, dot, length, Vec3};
use crate::types::Halfedge;

/// Marks no component.
const NONE: u32 = u32::MAX;

/// Corner `i` of triangle `t`: the start vert of its halfedge `3 t + i`.
fn corner(mesh: &ManifoldImpl, t: usize, i: usize) -> Vec3 {
    mesh.vert_pos[mesh.halfedge[3 * t + i].start_vert as usize]
}

/// The largest absolute component of `v` (NaN if any component is NaN).
fn max_abs(v: Vec3) -> f64 {
    let m = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if v.x.is_nan() || v.y.is_nan() || v.z.is_nan() {
        f64::NAN
    } else {
        m
    }
}

/// `v` divided by its largest absolute component, so that its largest
/// component is exactly +-1 (a power-free rescale: no square of `v`'s
/// magnitude is ever formed). `None` when `v` is zero or not finite.
fn unit_max(v: Vec3) -> Option<(Vec3, f64)> {
    let m = max_abs(v);
    if m > 0.0 && m.is_finite() {
        Some((v / m, m))
    } else {
        None
    }
}

/// Euclidean length of `v` without overflow or underflow: `m * length(v / m)`
/// with `m` its largest absolute component (0 for the zero vector).
fn robust_length(v: Vec3) -> f64 {
    match unit_max(v) {
        Some((u, m)) => m * length(u),
        None if max_abs(v) == 0.0 => 0.0,
        None => f64::NAN,
    }
}

/// Triangle `t`'s edges from corner 0, each rescaled by [`unit_max`], with
/// their scales. `None` when either edge is zero or not finite.
fn scaled_edges(mesh: &ManifoldImpl, t: usize) -> Option<(Vec3, f64, Vec3, f64)> {
    let v0 = corner(mesh, t, 0);
    let (e1, m1) = unit_max(corner(mesh, t, 1) - v0)?;
    let (e2, m2) = unit_max(corner(mesh, t, 2) - v0)?;
    Some((e1, m1, e2, m2))
}

/// The size by which a component's reference triangle is chosen: its doubled
/// area, `length(cross(e1 / m1, e2 / m2)) * m1 * m2` (see [`scaled_edges`]).
/// The cross product of the rescaled edges has components of at most 2, so
/// its length neither overflows nor underflows; the product with the edge
/// scales does only for edges beyond about 1e+-154, where it ties at inf or 0
/// and the tie-break picks the triangle. 0 for a triangle with a zero edge,
/// NaN for a non-finite one.
pub(super) fn doubled_area(mesh: &ManifoldImpl, t: usize) -> f64 {
    match scaled_edges(mesh, t) {
        Some((e1, m1, e2, m2)) => length(cross(e1, e2)) * m1 * m2,
        None => {
            let v0 = corner(mesh, t, 0);
            let finite = |v: Vec3| max_abs(v - v0).is_finite();
            if finite(corner(mesh, t, 1)) && finite(corner(mesh, t, 2)) {
                0.0
            } else {
                f64::NAN
            }
        }
    }
}

/// Triangle `t`'s unit normal, a finite unit vector whenever the triangle is
/// finite and not exactly degenerate, at any coordinate scale: the cross
/// product of the rescaled edges, rescaled again by its largest component and
/// then normalised. `None` when that cross product is zero or not finite.
pub(super) fn unit_normal(mesh: &ManifoldImpl, t: usize) -> Option<Vec3> {
    let (e1, _, e2, _) = scaled_edges(mesh, t)?;
    let (n, _) = unit_max(cross(e1, e2))?;
    Some(n / length(n))
}

/// Connected component of every triangle ([`NONE`] for removed ones) and the
/// number of components, numbered in order of their lowest-index triangle.
pub(super) fn label_components(mesh: &ManifoldImpl) -> (Vec<u32>, usize) {
    let num_tri = mesh.num_tri();
    let he = &mesh.halfedge;
    let live = |t: usize| he[3 * t].paired_halfedge >= 0;

    // Flood fill, seeded in ascending triangle order.
    let mut comp = vec![NONE; num_tri];
    let mut num_comp = 0u32;
    let mut stack: Vec<usize> = Vec::new();
    for seed in 0..num_tri {
        if comp[seed] != NONE || !live(seed) {
            continue;
        }
        comp[seed] = num_comp;
        stack.push(seed);
        while let Some(t) = stack.pop() {
            for i in 0..3 {
                let pair = he[3 * t + i].paired_halfedge;
                if pair < 0 {
                    continue;
                }
                let n = pair as usize / 3;
                if comp[n] == NONE {
                    comp[n] = num_comp;
                    stack.push(n);
                }
            }
        }
        num_comp += 1;
    }
    (comp, num_comp as usize)
}

/// Each component's reference triangle: the largest by [`doubled_area`]
/// ([`NONE`] when every one of its areas is NaN). Strict `>` while scanning
/// in ascending order from -1 keeps the lowest index on a tie.
pub(super) fn largest_triangles(mesh: &ManifoldImpl, comp: &[u32], num_comp: usize) -> Vec<u32> {
    let mut best_len = vec![-1.0f64; num_comp];
    let mut best_tri = vec![NONE; num_comp];
    for (t, &c) in comp.iter().enumerate() {
        if c == NONE {
            continue;
        }
        let len = doubled_area(mesh, t);
        if len > best_len[c as usize] {
            best_len[c as usize] = len;
            best_tri[c as usize] = t as u32;
        }
    }
    best_tri
}

/// How far a vert of a component may lie from its reference: epsilon for an
/// old vert (index below `first_new_vert`), the tolerance for a new one, and
/// epsilon for every vert when `first_new_vert == 0` (no old verts), exactly
/// the split `collapse_short_edges` makes.
fn threshold(mesh: &ManifoldImpl, vert: i32, first_new_vert: i32) -> f64 {
    if first_new_vert == 0 || vert < first_new_vert {
        mesh.epsilon
    } else {
        mesh.tolerance
    }
}

/// For each triangle, whether it belongs to a component that the pass removes
/// (see the header for the exact rule). Removed triangles are never flagged.
pub(super) fn flat_component_tris(mesh: &ManifoldImpl, first_new_vert: i32) -> Vec<bool> {
    let (comp, num_comp) = label_components(mesh);
    if num_comp == 0 {
        return vec![false; comp.len()];
    }
    let best_tri = largest_triangles(mesh, &comp, num_comp);

    // Per component: the reference corner and, when usable, the unit normal
    // (`None`: judge by distance to the corner instead). A component with no
    // reference triangle (every area NaN) is kept.
    let mut flat = vec![true; num_comp];
    let refs: Vec<(Vec3, Option<Vec3>)> = (0..num_comp)
        .map(|c| {
            let t = best_tri[c];
            if t == NONE {
                flat[c] = false;
                return (Vec3::splat(0.0), None);
            }
            (corner(mesh, t as usize, 0), unit_normal(mesh, t as usize))
        })
        .collect();

    for (t, &c) in comp.iter().enumerate() {
        if c == NONE || !flat[c as usize] {
            continue;
        }
        let (origin, normal) = refs[c as usize];
        for i in 0..3 {
            let vert = mesh.halfedge[3 * t + i].start_vert;
            let d = mesh.vert_pos[vert as usize] - origin;
            let dist = match normal {
                Some(n) => dot(d, n).abs(),
                None => robust_length(d),
            };
            // A NaN distance keeps the component.
            if dist.is_nan() || dist > threshold(mesh, vert, first_new_vert) {
                flat[c as usize] = false;
                break;
            }
        }
    }

    comp.iter()
        .map(|&c| c != NONE && flat[c as usize])
        .collect()
}

/// Removes every component [`flat_component_tris`] flags, marking its
/// halfedges removed the way `edge_op::remove_if_folded` does. Its verts are
/// left for `remove_unreferenced_verts`, and `sort_geometry` drops the
/// removed triangles with their face normals, triangle references and
/// unreferenced properties. Returns the number of triangles removed.
///
/// The pairing of the remaining triangles is untouched: a component's
/// halfedges pair only with each other.
pub(super) fn remove_flat_components(mesh: &mut ManifoldImpl, first_new_vert: i32) -> usize {
    let flat = flat_component_tris(mesh, first_new_vert);
    let mut removed = 0;
    for (t, _) in flat.iter().enumerate().filter(|(_, &f)| f) {
        for i in 0..3 {
            mesh.halfedge[3 * t + i] = Halfedge {
                start_vert: -1,
                end_vert: -1,
                paired_halfedge: -1,
                prop_vert: -1,
            };
        }
        removed += 1;
    }
    removed
}

#[cfg(test)]
#[path = "boolean_flat_components_tests.rs"]
mod tests;
