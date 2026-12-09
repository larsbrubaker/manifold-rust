// boolean_flat_sliver_tests.rs — Boolean regression test (attached to
// boolean_result_assemble.rs, whose clean-up it exercises): subtracting a
// solid from one equal to it up to a single rounding step must leave nothing,
// not a closed zero-volume shell. The pass that removes such shells,
// boolean_flat_components.rs, is tested here too: on Booleans (a touching
// intersection, a thin slab that must survive, a real component left
// bit-identical) and on hand-built impls (its classification).
//
// The case is the smallest found that reproduces the sliver behind
// `manifold::tests::minkowski_operands::
// test_cpp_minkowski_difference_distributes_over_cutter_union` (`solid` base):
// there the earlier Booleans that build `expected` leave one corner of a
// z = 1.125 face at z = 1.1250000000000002, one ulp into the solid, and
// `actual - expected` came back as a flat tetrahedron of area 0.033 and
// volume 8.7e-19. The same geometry rebuilt here as two boxes gives the same
// four-triangle shell (`synth` below with that case's coordinates gives the
// identical area 0.032986111111111105 and volume 8.67e-19).
//
// How the shell survives (traced on both cases): the exact kernel classifies
// B's tilted bottom triangle as inside A and A's bottom-face piece under it as
// outside B, which is correct to the bit: B really is thinner by a wedge one
// ulp thick. The raw Boolean output is therefore already a closed flat shell.
// The clean-up in `simplify_topology` then shrinks it to four triangles (an
// interior vertex of A's face fanned to the three corners of B's triangle)
// and stops: no edge is shorter than epsilon, no triangle is degenerate in
// its own projection, the three corner verts lie on two face groups but are
// not colinear on their boundary, and the interior vertex touches a third
// face group from each corner. Every pass is local to an edge or triangle;
// none looks at the thickness of a whole component.

use crate::linalg::Vec3;
use crate::manifold::Manifold;
use crate::types::{Error, MeshGL64};

/// The box [0, 3] x [0, 1] x [1, 2] as a `MeshGL64` (no f32 tolerance floor).
/// `fine` triangulates the bottom face (z = 1) through an interior vertex
/// (2, 0.125) and two edge vertices (1, 0) and (3, 0.25), which the side faces
/// share; otherwise the bottom face is two triangles split along the diagonal
/// from (0, 0) to (3, 1). `lift` raises the bottom corner (3, 0, 1) in z.
fn box_mesh(fine: bool, lift: f64) -> Manifold {
    let mut verts = vec![
        [0.0, 0.0, 1.0],
        [3.0, 0.0, 1.0 + lift],
        [0.0, 1.0, 1.0],
        [3.0, 1.0, 1.0],
        [0.0, 0.0, 2.0],
        [3.0, 0.0, 2.0],
        [0.0, 1.0, 2.0],
        [3.0, 1.0, 2.0],
    ];
    let shared: [[u64; 3]; 6] = [
        [4, 5, 7],
        [4, 7, 6],
        [2, 6, 7],
        [2, 7, 3],
        [0, 4, 6],
        [0, 6, 2],
    ];
    let mut tris: Vec<[u64; 3]> = shared.to_vec();
    if fine {
        verts.push([1.0, 0.0, 1.0]); // 8: on the y = 0 bottom edge
        verts.push([2.0, 0.125, 1.0]); // 9: inside the bottom face
        verts.push([3.0, 0.25, 1.0]); // 10: on the x = 3 bottom edge
        tris.extend([
            // bottom
            [8, 9, 1],
            [8, 3, 9],
            [9, 10, 1],
            [9, 3, 10],
            [0, 3, 8],
            [0, 2, 3],
            // y = 0 and x = 3 sides, through vertices 8 and 10
            [0, 8, 4],
            [8, 1, 5],
            [8, 5, 4],
            [1, 10, 5],
            [10, 3, 7],
            [10, 7, 5],
        ]);
    } else {
        tris.extend([
            [0, 3, 1],
            [0, 2, 3],
            [0, 1, 5],
            [0, 5, 4],
            [1, 3, 7],
            [1, 7, 5],
        ]);
    }
    let mut mesh = MeshGL64 {
        num_prop: 3,
        ..Default::default()
    };
    for v in &verts {
        mesh.vert_properties.extend(v);
    }
    for t in &tris {
        mesh.tri_verts.extend(t);
    }
    Manifold::from_mesh_gl64(&mesh)
}

/// Each connected component's thickness: the largest distance of its
/// vertices from the plane of its largest triangle.
fn component_thicknesses(m: &Manifold) -> Vec<f64> {
    m.decompose()
        .iter()
        .map(|part| {
            let mesh = part.get_mesh_gl64(-1);
            let np = mesh.num_prop as usize;
            let p = |v: u64| {
                let i = v as usize * np;
                [
                    mesh.vert_properties[i],
                    mesh.vert_properties[i + 1],
                    mesh.vert_properties[i + 2],
                ]
            };
            let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
            let mut best = (0.0, [0.0; 3], [0.0; 3]);
            for t in mesh.tri_verts.chunks(3) {
                let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
                let (u, v) = (sub(b, a), sub(c, a));
                let n = [
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                ];
                let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                if len > best.0 {
                    best = (len, [n[0] / len, n[1] / len, n[2] / len], a);
                }
            }
            mesh.tri_verts
                .iter()
                .map(|&v| {
                    let d = sub(p(v), best.2);
                    (d[0] * best.1[0] + d[1] * best.1[1] + d[2] * best.1[2]).abs()
                })
                .fold(0.0, f64::max)
        })
        .collect()
}

/// A box minus the same box with one bottom corner lifted a single ulp into
/// the solid leaves nothing, and in particular no flat closed shell.
///
/// Before the flat-component pass (boolean_flat_components.rs) the
/// difference was 4 triangles, area 2, volume 5.6e-17, thickness 8.3e-17
/// against an epsilon of 3e-12.
#[test]
fn box_minus_box_with_a_corner_one_ulp_inside_leaves_nothing() {
    let a = box_mesh(true, 0.0);
    let b = box_mesh(false, f64::EPSILON);
    assert_eq!(a.status(), Error::NoError);
    assert_eq!(b.status(), Error::NoError);
    assert_eq!((a.num_tri(), b.num_tri()), (18, 12));

    let diff = &a - &b;
    assert_eq!(diff.status(), Error::NoError);
    let eps = diff.get_epsilon();
    let thick = component_thicknesses(&diff);
    let flat: Vec<f64> = thick.iter().copied().filter(|&t| t <= eps).collect();
    assert!(
        diff.is_empty() && flat.is_empty(),
        "A - B should be empty: {} triangles, area {:e}, volume {:e}, \
         component thicknesses {thick:?} (epsilon {eps:e}), {} flat",
        diff.num_tri(),
        diff.surface_area(),
        diff.volume(),
        flat.len()
    );
}

/// Two unit cubes that only touch, at x = 1, intersect in nothing. Before the
/// flat-component pass (boolean_flat_components.rs) the exact kernel kept
/// both touching faces and the result was a 4-triangle closed shell of area 2
/// and thickness 0 (the case `boolean3::tests::test_boolean_volumes` checks by
/// volume only).
#[test]
fn intersection_of_touching_cubes_is_empty() {
    let m1 = Manifold::cube(Vec3::splat(1.0), false);
    let m2 = Manifold::cube(Vec3::new(2.0, 1.0, 1.0), false).translate(Vec3::new(1.0, 0.0, 0.0));
    let r = m1.intersection(&m2);
    assert_eq!(r.status(), Error::NoError);
    assert!(r.is_empty());
    assert_eq!((r.num_tri(), r.num_vert()), (0, 0));
    let mesh = r.get_mesh_gl64(-1);
    assert!(mesh.tri_verts.is_empty() && mesh.vert_properties.is_empty());
}

/// A detached slab thinner than any edge of the operands but still about 14
/// times the result's tolerance (2^-34 = 5.8e-11 against 4e-12) is real
/// geometry and is kept, with its exact volume.
#[test]
fn a_detached_slab_above_the_tolerance_is_kept() {
    let t = 2f64.powi(-34);
    let unit = Manifold::cube(Vec3::splat(1.0), false);
    let two = unit.union(&unit.translate(Vec3::new(2.0, 0.0, 0.0)));
    // Cuts the second cube down to the slab z in [0, t].
    let cutter = Manifold::cube(Vec3::new(2.5, 3.0, 2.0), false).translate(Vec3::new(1.5, -1.0, t));
    let r = &two - &cutter;
    assert_eq!(r.status(), Error::NoError);
    assert_eq!(r.get_tolerance(), 4e-12);
    assert!(t > 10.0 * r.get_tolerance());
    assert_eq!(r.num_tri(), 24);
    assert_eq!(r.volume(), 1.0 + t);
    let parts = r.decompose();
    let vols: Vec<f64> = parts.iter().map(|p| p.volume()).collect();
    assert_eq!(vols, vec![1.0, t]);
    assert_eq!(component_thicknesses(&r)[1], t);
}

/// Removing a flat shell leaves the rest of the result exactly as the same
/// Boolean gives it when no shell forms: A (the fine box plus a separate unit
/// cube) minus the plain box, once with the box's corner lifted one ulp (a
/// flat 4-triangle shell beside the cube before the pass) and once not.
#[test]
fn removing_a_flat_shell_leaves_the_real_component_bit_identical() {
    let cube = Manifold::cube(Vec3::splat(1.0), false).translate(Vec3::new(5.0, 0.0, 1.0));
    let a = box_mesh(true, 0.0).union(&cube);
    let with_shell = &a - &box_mesh(false, f64::EPSILON);
    let without = &a - &box_mesh(false, 0.0);
    assert_eq!(with_shell.status(), Error::NoError);
    assert_eq!((with_shell.num_tri(), with_shell.num_vert()), (12, 8));
    assert_eq!(with_shell.decompose().len(), 1);
    let x = with_shell.get_mesh_gl64(-1);
    let y = without.get_mesh_gl64(-1);
    assert_eq!(x.vert_properties, y.vert_properties);
    assert_eq!(x.tri_verts, y.tri_verts);
    assert_eq!(x.face_id, y.face_id);
    assert_eq!(x.run_index, y.run_index);
    // The runs name the same inputs, except that each subtrahend is its own
    // mesh with its own original ID.
    assert_eq!(x.run_original_id[..2], y.run_original_id[..2]);
    assert_eq!(x.run_original_id.len(), y.run_original_id.len());
}

/// A unit cube composed with a detached plate 1e-3 thick at x = 3, which no
/// Boolean below touches.
fn cube_and_plate() -> Manifold {
    let cube = Manifold::cube(Vec3::splat(1.0), false);
    let plate =
        Manifold::cube(Vec3::new(1.0, 1.0, 1e-3), false).translate(Vec3::new(3.0, 0.0, 0.0));
    Manifold::compose(&[cube, plate])
}

/// The volumes of `r`'s connected components, in `decompose` order.
fn part_volumes(r: &Manifold) -> Vec<f64> {
    r.decompose().iter().map(|p| p.volume()).collect()
}

/// A part of an operand that the Boolean never cuts keeps its input verts, and
/// input verts may move only by epsilon, so the other operand's large
/// tolerance must not delete it however thin it is (1e-3 here, against a
/// tolerance of 0.01). Holding every vert to the tolerance deleted the plate
/// from `A - far` and `A - nick` (1 component each), while `A + far`, which
/// takes the compose shortcut and never reaches the pass, kept it.
#[test]
fn an_untouched_thin_part_survives_the_other_operands_tolerance() {
    let a = cube_and_plate();
    let far = Manifold::cube(Vec3::splat(1.0), false)
        .translate(Vec3::new(100.0, 0.0, 0.0))
        .set_tolerance(0.01);
    let nick = Manifold::cube(Vec3::splat(0.5), false)
        .translate(Vec3::new(0.75, 0.75, 0.75))
        .set_tolerance(0.01);

    let minus_far = &a - &far;
    assert_eq!(minus_far.get_tolerance(), 0.01);
    assert_eq!((minus_far.num_tri(), minus_far.num_vert()), (24, 16));
    assert_eq!(part_volumes(&minus_far), vec![1.0, 0.001]);

    let plus_far = &a + &far;
    assert_eq!(plus_far.num_tri(), 36);
    assert_eq!(part_volumes(&plus_far)[..2], [1.0, 0.001]);

    let minus_nick = &a - &nick;
    assert_eq!((minus_nick.num_tri(), minus_nick.num_vert()), (36, 22));
    assert_eq!(part_volumes(&minus_nick), vec![0.984375, 0.001]);
}

/// The tolerance branch: a detached slab cut out by the Boolean, so that its
/// top verts are new, is removed when thinner than the result's tolerance
/// (0.01, raised on one operand by `set_tolerance`) and kept when thicker.
/// The unit cube beside it keeps old verts in the result, so new verts are
/// held to the tolerance (`first_new_vert > 0`).
#[test]
fn a_cut_slab_thinner_than_the_tolerance_is_removed() {
    let slab_of = |t: f64| {
        let unit = Manifold::cube(Vec3::splat(1.0), false);
        let bar =
            Manifold::cube(Vec3::new(4.0, 1.0, 1.0), false).translate(Vec3::new(3.0, 0.0, 0.0));
        let a = Manifold::compose(&[unit, bar]);
        let cover = Manifold::cube(Vec3::splat(3.0), false).translate(Vec3::splat(-1.0));
        // Keeps the bar's x in [4, 6] and z in [0, t].
        let cut = Manifold::cube(Vec3::new(2.0, 3.0, 2.0), false).translate(Vec3::new(
            4.0,
            -1.0,
            t - 2.0,
        ));
        let b = Manifold::compose(&[cover, cut]).set_tolerance(0.01);
        a.intersection(&b)
    };
    // 1e-3: a 12-triangle slab of volume 2e-3 whose verts are all new,
    // 1e-3 thick, removed by the pass.
    let thin = slab_of(1e-3);
    assert_eq!(thin.status(), Error::NoError);
    assert_eq!((thin.num_tri(), thin.num_vert()), (12, 8));
    assert_eq!(part_volumes(&thin), vec![1.0]);

    let thick = slab_of(0.02);
    assert_eq!((thick.num_tri(), thick.num_vert()), (24, 16));
    assert_eq!(part_volumes(&thick), vec![1.0, 0.040000000000000036]);
}

/// The epsilon branch: when the result keeps no vert of either operand
/// (`first_new_vert == 0`), `collapse_short_edges` and this pass hold every
/// vert to epsilon. Two crossing bars meet in a 1e-3 slab whose corners are
/// all edge-face crossings; the tolerance is 0.01, yet the slab is kept.
#[test]
fn a_result_without_old_verts_is_held_to_epsilon() {
    let t = 1e-3;
    let x_bar = Manifold::cube(Vec3::new(4.0, 1.0, t), false).translate(Vec3::new(-2.0, 0.0, 0.0));
    let y_bar = Manifold::cube(Vec3::new(1.0, 4.0, 2.0), false)
        .translate(Vec3::new(0.0, -2.0, -1.0))
        .set_tolerance(0.01);
    let r = x_bar.intersection(&y_bar);
    assert_eq!(r.get_tolerance(), 0.01);
    assert_eq!((r.num_tri(), r.num_vert()), (12, 8));
    assert_eq!(r.volume(), 0.001);
}

/// A thin void, a component of negative volume, is removed like a thin solid.
/// P is a cube with a flat frustum-shaped void (bottom 2 x 2 at z = 1, its
/// sides sloping in by 0.5 over a height of 0.02); Q fills all of it above
/// z = 1 + t. At t = 1e-3 the void left is a 12-triangle shell of volume
/// -3.9e-3: its old verts (the void's bottom) on the plane of its largest
/// triangle, its new ones 1e-3 above, under the tolerance of 0.01. Its sides
/// slope so gently that no old-to-new edge is shorter than the tolerance, so
/// `collapse_short_edges` leaves it to this pass.
#[test]
fn a_thin_void_is_removed() {
    let union_at = |t: f64| {
        let void = Manifold::cube(Vec3::new(2.0, 2.0, 0.02), true)
            .warp(|p: &mut Vec3| {
                let f = 1.0 - 0.25 * (p.z / 0.01 + 1.0);
                p.x *= f;
                p.y *= f;
            })
            .translate(Vec3::new(2.0, 2.0, 1.01));
        let p = &Manifold::cube(Vec3::splat(4.0), false) - &void;
        let q = Manifold::cube(Vec3::new(3.0, 3.0, 2.5), false)
            .translate(Vec3::new(0.5, 0.5, 1.0 + t))
            .set_tolerance(0.01);
        &p + &q
    };
    let filled = union_at(1e-3);
    assert_eq!(filled.status(), Error::NoError);
    assert_eq!((filled.num_tri(), filled.num_vert()), (12, 8));
    assert_eq!((filled.volume(), filled.surface_area()), (64.0, 96.0));
    assert_eq!(filled.genus(), 0);

    let kept = union_at(0.015);
    assert_eq!((kept.num_tri(), kept.num_vert()), (24, 16));
    assert_eq!(kept.volume(), 63.959687499999994);
}

/// The plane computation neither overflows nor underflows: a cube minus or
/// plus a copy offset by half its side is not emptied at any scale (the pass
/// once emptied all six of these, through an infinite or zero doubled area).
/// The counts are the Boolean's own at these scales (24 and 36 at scale 1;
/// the difference's 28, 20 and 20 are its existing precision there), not
/// this pass's doing: it removes nothing from any of them.
#[test]
fn extreme_scales_are_not_emptied() {
    for (s, diff_tris, union_tris) in [(1e-150, 28, 40), (1e-100, 20, 32), (1e80, 20, 32)] {
        let c1 = Manifold::cube(Vec3::splat(s), false);
        let c2 = c1.translate(Vec3::splat(s / 2.0));
        let diff = &c1 - &c2;
        let union = &c1 + &c2;
        for (r, tris) in [(&diff, diff_tris), (&union, union_tris)] {
            assert_eq!(r.status(), Error::NoError, "scale {s:e}");
            assert_eq!(r.num_tri(), tris, "scale {s:e}");
            assert_eq!(r.decompose().len(), 1, "scale {s:e}");
        }
    }
}
