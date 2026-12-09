// boolean_flat_components_tests.rs — unit tests of the flat-component pass
// (boolean_flat_components.rs) on hand-built impls: the per-vert threshold
// (old verts at epsilon, new ones at the tolerance), the reference-triangle
// tie-break, the unusable-normal rule, and the plane computation at extreme
// coordinate scales. The pass's behaviour inside Booleans is tested in
// boolean_flat_sliver_tests.rs.

use super::{
    doubled_area, flat_component_tris, label_components, largest_triangles, remove_flat_components,
    unit_normal,
};
use crate::impl_mesh::ManifoldImpl;
use crate::linalg::{length, IVec3, Vec3};

const EPS: f64 = 1e-6;
const TOL: f64 = 1e-3;

/// Faces of the tetrahedron on verts `o..o + 4`, consistently oriented.
fn tet(o: i32) -> [[i32; 3]; 4] {
    [
        [o, o + 2, o + 1],
        [o, o + 1, o + 3],
        [o + 1, o + 2, o + 3],
        [o, o + 3, o + 2],
    ]
}

/// An impl with the given verts and triangles, epsilon `eps` and tolerance
/// `tol`.
fn impl_of(verts: &[[f64; 3]], tris: &[[i32; 3]], eps: f64, tol: f64) -> ManifoldImpl {
    let mut m = ManifoldImpl::new();
    m.vert_pos = verts.iter().map(|v| Vec3::new(v[0], v[1], v[2])).collect();
    let t: Vec<IVec3> = tris.iter().map(|t| IVec3::new(t[0], t[1], t[2])).collect();
    m.create_halfedges(&t, &[]);
    m.epsilon = eps;
    m.tolerance = tol;
    m
}

/// A tetrahedron on a base of doubled area 16 (its largest face) with its
/// apex, vert 3, `h` above it, all scaled by `s`.
fn low_tet(h: f64, s: f64) -> Vec<[f64; 3]> {
    vec![
        [0.0, 0.0, 0.0],
        [4.0 * s, 0.0, 0.0],
        [0.0, 4.0 * s, 0.0],
        [s, s, h],
    ]
}

fn flat(h: f64, first_new_vert: i32) -> Vec<bool> {
    flat_component_tris(
        &impl_of(&low_tet(h, 1.0), &tet(0), EPS, TOL),
        first_new_vert,
    )
}

#[test]
fn a_new_vert_may_lie_within_the_tolerance_of_the_plane() {
    // Verts 0..3 old, the apex new.
    assert_eq!(flat(TOL, 3), vec![true; 4]);
    assert_eq!(flat(2.0 * TOL, 3), vec![false; 4]);
}

#[test]
fn an_old_vert_may_lie_only_within_epsilon_of_the_plane() {
    // Every vert old.
    assert_eq!(flat(EPS, 4), vec![true; 4]);
    assert_eq!(flat(2.0 * EPS, 4), vec![false; 4]);
    assert_eq!(flat(TOL, 4), vec![false; 4]);
}

#[test]
fn without_old_verts_every_vert_is_held_to_epsilon() {
    // `first_new_vert == 0`, as `collapse_short_edges` reads it.
    assert_eq!(flat(EPS, 0), vec![true; 4]);
    assert_eq!(flat(TOL, 0), vec![false; 4]);
}

#[test]
fn each_component_is_judged_on_its_own() {
    let mut verts = low_tet(0.5 * EPS, 1.0);
    verts.extend(low_tet(1.0, 1.0).iter().map(|v| [v[0] + 10.0, v[1], v[2]]));
    let mut tris = tet(0).to_vec();
    tris.extend(tet(4));
    let mut m = impl_of(&verts, &tris, EPS, TOL);
    assert_eq!(label_components(&m), (vec![0, 0, 0, 0, 1, 1, 1, 1], 2));
    let expected: Vec<bool> = (0..8).map(|t| t < 4).collect();
    assert_eq!(flat_component_tris(&m, 8), expected);

    // Removal marks the flat triangles' halfedges removed and leaves the
    // other component's pairing alone.
    let kept: Vec<_> = m.halfedge[12..].to_vec();
    assert_eq!(remove_flat_components(&mut m, 8), 4);
    assert!(m.halfedge[..12].iter().all(|h| (
        h.start_vert,
        h.end_vert,
        h.paired_halfedge,
        h.prop_vert
    ) == (-1, -1, -1, -1)));
    assert_eq!(m.halfedge[12..], kept[..]);
    // Removed triangles belong to no component and are not flagged again.
    assert_eq!(label_components(&m).1, 1);
    assert_eq!(flat_component_tris(&m, 8), vec![false; 8]);
}

/// Without a usable normal a component is removed only when it is point-like:
/// every vert within its threshold of the reference corner.
#[test]
fn without_a_normal_only_a_point_like_component_is_flat() {
    let colinear =
        |step: f64| -> Vec<[f64; 3]> { (0..4).map(|i| [i as f64 * step, 0.0, 0.0]).collect() };
    let m = impl_of(&colinear(0.3 * EPS), &tet(0), EPS, TOL);
    assert_eq!(unit_normal(&m, 0), None);
    assert_eq!(flat_component_tris(&m, 4), vec![true; 4]);
    let m = impl_of(&[[1.0, 2.0, 3.0]; 4], &tet(0), EPS, TOL);
    assert_eq!(flat_component_tris(&m, 4), vec![true; 4]);

    // A long colinear component has no area anywhere, yet is not a point.
    let m = impl_of(&colinear(1.0), &tet(0), EPS, TOL);
    assert_eq!(largest_triangles(&m, &[0; 4], 1), vec![0]);
    assert_eq!(flat_component_tris(&m, 4), vec![false; 4]);
    // New verts are held to the tolerance from the corner.
    let m = impl_of(&colinear(0.3 * TOL), &tet(0), EPS, TOL);
    assert_eq!(flat_component_tris(&m, 1), vec![true; 4]);
    assert_eq!(flat_component_tris(&m, 4), vec![false; 4]);
}

#[test]
fn a_non_finite_vert_keeps_its_component() {
    let mut verts = low_tet(0.0, 1.0);
    verts[3][2] = f64::NAN;
    let m = impl_of(&verts, &tet(0), EPS, TOL);
    assert_eq!(flat_component_tris(&m, 4), vec![false; 4]);
    verts[3][2] = f64::INFINITY;
    let m = impl_of(&verts, &tet(0), EPS, TOL);
    assert_eq!(flat_component_tris(&m, 4), vec![false; 4]);
}

#[test]
fn the_largest_triangle_tie_goes_to_the_lowest_index() {
    // A disphenoid: all four faces have the same doubled area to the bit.
    let verts = [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ];
    let faces = tet(0);
    for first in 0..4 {
        let tris: Vec<[i32; 3]> = (0..4).map(|i| faces[(first + i) % 4]).collect();
        let m = impl_of(&verts, &tris, EPS, TOL);
        let areas: Vec<f64> = (0..4).map(|t| doubled_area(&m, t)).collect();
        assert!(areas.iter().all(|&a| a == areas[0]), "{areas:?}");
        assert_eq!(largest_triangles(&m, &[0; 4], 1), vec![0]);
    }
    // A strictly larger triangle wins wherever it sits.
    let m = impl_of(&low_tet(1.0, 1.0), &tet(0), EPS, TOL);
    assert_eq!(doubled_area(&m, 0), 16.0);
    assert_eq!(largest_triangles(&m, &[0; 4], 1), vec![0]);
    let rotated: Vec<[i32; 3]> = (0..4).map(|i| tet(0)[(i + 1) % 4]).collect();
    let m = impl_of(&low_tet(1.0, 1.0), &rotated, EPS, TOL);
    assert_eq!(largest_triangles(&m, &[0; 4], 1), vec![3]);
}

/// The normal is a finite unit vector at any scale, and with it a real
/// tetrahedron is never flat while a flat one is, with epsilon and tolerance
/// scaled as a mesh's are (`kPrecision * scale`). At 1e+-200 the doubled
/// areas tie at 0 or inf (all four faces of the real tetrahedron), and the
/// tie-break's choice still gives a usable normal.
#[test]
fn the_plane_is_exact_at_extreme_scales() {
    for s in [1e-200, 1e-150, 1e-100, 1.0, 1e80, 1e200] {
        let (eps, tol) = (1e-12 * s, 1e-9 * s);
        let real = impl_of(&low_tet(s, s), &tet(0), eps, tol);
        let n = unit_normal(&real, 0).expect("usable normal");
        assert_eq!((n.x, n.y, n.z), (0.0, 0.0, -1.0), "scale {s:e}");
        assert_eq!(flat_component_tris(&real, 3), vec![false; 4], "scale {s:e}");
        // A tilted face's normal is unit length too.
        let n = unit_normal(&real, 2).expect("usable normal");
        assert!((length(n) - 1.0).abs() < 1e-15, "scale {s:e}");

        let flat_tet = impl_of(&low_tet(0.5 * tol, s), &tet(0), eps, tol);
        assert_eq!(
            flat_component_tris(&flat_tet, 3),
            vec![true; 4],
            "scale {s:e}"
        );
        assert_eq!(
            flat_component_tris(&flat_tet, 4),
            vec![false; 4],
            "scale {s:e}"
        );
    }
    // The doubled area is exact within about 1e+-154.
    for s in [1e-150, 1e80] {
        let m = impl_of(&low_tet(s, s), &tet(0), 0.0, 0.0);
        assert_eq!(doubled_area(&m, 0), 16.0 * s * s);
    }
}
