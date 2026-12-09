// Minkowski operand handling: which solid the sum or difference is built
// from, and in which order. The cases are ported from upstream Manifold's
// test/boolean_test.cpp as fixed after v3.5.4 by PRs #1969, #1971, #2002 and
// #2012. Each fixed an old defect:
//  * #1969: the sum was seeded with the unshifted base, which lies outside
//    the sum when the tool misses the origin; the seed now lies in the sum.
//  * #1971: the erosion swapped a convex base with a non-convex cutter and
//    eroded the cutter instead; it now keeps its operands.
//  * #2002: eroding an empty base returned the cutter; it now returns the
//    empty base.
//  * #2012: non-convex pairs left enclosed volume that no face-pair hull
//    reaches (unfilled in the sum, uneroded in the difference); each
//    boundary component is now seeded.
// `minkowski.rs` is the code under test, reached through the public
// `Manifold::minkowski_sum` / `minkowski_difference`.
//
// The tests marked "not an upstream port" are our own: exact pins for the
// fixed outputs, and the same seed in the Rust-only entry point
// `Manifold::try_dilate_by_convex` (`convex_dilation.rs`). The dilation ones
// live here rather than beside the other dilation tests because they use
// this file's `same_solid` helper, which `manifold::tests` cannot export to
// `convex_dilation`'s test module.
//
// Every case collects its failures and panics once at the end, so one run
// names every failing sub-case (pair, offset, rotation, base, cutter).

use super::*;
use crate::linalg::Vec3;
use crate::types::Error;

/// Upstream's "same solid": both statuses clean, volumes within 1e-8, and
/// neither `actual - expected` nor `expected - actual` leaves anything.
fn same_solid(actual: &Manifold, expected: &Manifold) -> Result<(), String> {
    if actual.status() != Error::NoError {
        return Err(format!("actual status {:?}", actual.status()));
    }
    if expected.status() != Error::NoError {
        return Err(format!("expected status {:?}", expected.status()));
    }
    let mut problems = Vec::new();
    if (actual.volume() - expected.volume()).abs() > 1e-8 {
        problems.push(format!(
            "volume {} expected {}",
            actual.volume(),
            expected.volume()
        ));
    }
    let excess = actual - expected;
    let missing = expected - actual;
    if excess.status() != Error::NoError {
        problems.push(format!("excess status {:?}", excess.status()));
    } else if !excess.is_empty() {
        problems.push(format!("excess volume {}", excess.volume()));
    }
    if missing.status() != Error::NoError {
        problems.push(format!("missing status {:?}", missing.status()));
    } else if !missing.is_empty() {
        problems.push(format!("missing volume {}", missing.volume()));
    }
    if problems.is_empty() {
        Ok(())
    } else {
        Err(problems.join(", "))
    }
}

/// gtest's EXPECT_DOUBLE_EQ: within 4 units in the last place.
fn double_eq(a: f64, b: f64) -> bool {
    a == b || (a - b).abs() <= 4.0 * f64::EPSILON * a.abs().max(b.abs())
}

fn finish(test: &str, failures: Vec<String>) {
    assert!(
        failures.is_empty(),
        "{test}: {} failing check(s):\n  {}",
        failures.len(),
        failures.join("\n  ")
    );
}

/// The upstream cross: a 4×1×1 bar through a 1×2×1 bar, both centred.
fn cross() -> Manifold {
    &Manifold::cube(Vec3::new(4.0, 1.0, 1.0), true)
        + &Manifold::cube(Vec3::new(1.0, 2.0, 1.0), true)
}

/// An axis-aligned box as (min, max).
type Aabb = ([f64; 3], [f64; 3]);

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

/// Upstream's `makeSolid`: the union of the boxes, built as a left fold.
fn make_solid(boxes: &[Aabb]) -> Manifold {
    let parts: Vec<Manifold> = boxes
        .iter()
        .map(|(lo, hi)| Manifold::cube(v(*hi) - v(*lo), false).translate(v(*lo)))
        .collect();
    Manifold::batch_boolean(&parts, OpType::Add)
}

/// The upstream `MinkowskiSumTranslatedComponents` inputs, index for index.
fn translated_component_inputs() -> Vec<Vec<Aabb>> {
    let mut inputs: Vec<Vec<Aabb>> = vec![
        vec![([0., 0., 0.], [1., 1., 1.])],
        vec![([0., 0., 0.], [2., 1., 1.]), ([0., 0., 0.], [1., 2., 1.])],
        vec![([0., 0., 0.], [1., 1., 1.]), ([20., 0., 0.], [21., 1., 1.])],
        vec![
            ([10., 0., 0.], [15., 5., 5.]),
            ([40., 0., 0.], [45., 5., 5.]),
        ],
        vec![
            ([0., 0., 0.], [3., 1., 1.]),
            ([0., 2., 0.], [3., 3., 1.]),
            ([0., 1., 0.], [1., 2., 1.]),
            ([2., 1., 0.], [3., 2., 1.]),
        ],
        vec![
            ([0., 0., 0.], [5., 5., 1.]),
            ([0., 0., 4.], [5., 5., 5.]),
            ([0., 0., 1.], [5., 1., 4.]),
            ([0., 4., 1.], [5., 5., 4.]),
            ([0., 1., 1.], [1., 4., 4.]),
            ([4., 1., 1.], [5., 4., 4.]),
        ],
    ];
    // A separate solid nested inside the cavity adds a third surface component.
    let mut nested = inputs.last().cloned().unwrap_or_default();
    nested.push(([2., 2., 2.], [3., 3., 3.]));
    inputs.push(nested);
    inputs
}

/// Every pairwise box sum of two box lists: the exact Minkowski sum of their
/// unions.
fn box_sums(a: &[Aabb], b: &[Aabb]) -> Vec<Aabb> {
    let mut out = Vec::new();
    for (alo, ahi) in a {
        for (blo, bhi) in b {
            out.push((
                [alo[0] + blo[0], alo[1] + blo[1], alo[2] + blo[2]],
                [ahi[0] + bhi[0], ahi[1] + bhi[1], ahi[2] + bhi[2]],
            ));
        }
    }
    out
}

/// C++ TEST(Boolean, ConvexNonConvexMinkowskiDifference) — convex ⊖
/// non-convex must erode the convex base, not the cutter.
#[test]
fn test_cpp_convex_non_convex_minkowski_difference() {
    let mut failures = Vec::new();
    let cube = Manifold::cube(Vec3::splat(10.0), true);
    let cross = cross();
    for rotation in [0.0, 90.0] {
        let cutter = cross.rotate(0.0, 0.0, rotation);
        let size = if rotation == 0.0 {
            Vec3::new(6.0, 8.0, 9.0)
        } else {
            Vec3::new(8.0, 6.0, 9.0)
        };
        for offset in [Vec3::splat(0.0), Vec3::new(12.0, -7.0, 3.0)] {
            let label = format!("rotation {rotation} offset {}", offset.x);
            let input = cube.translate(offset);
            let expected = Manifold::cube(size, true).translate(offset);
            let result = input.minkowski_difference(&cutter);
            if let Err(e) = same_solid(&result, &expected) {
                failures.push(format!("{label}: {e}"));
            }
            if !double_eq(input.volume(), 1000.0) {
                failures.push(format!("{label}: input volume {}", input.volume()));
            }
            if !double_eq(cutter.volume(), 5.0) {
                failures.push(format!("{label}: cutter volume {}", cutter.volume()));
            }
        }
        // Swapping these operands is not an equivalent operation.
        let swapped = cutter.minkowski_difference(&cube);
        if !swapped.is_empty() {
            failures.push(format!(
                "rotation {rotation}: cutter ⊖ cube not empty, volume {}",
                swapped.volume()
            ));
        }
        // A cutter whose boundary surrounds A must still remove all of A.
        for offset in [Vec3::splat(0.0), Vec3::new(-7.0, 4.0, 2.0)] {
            let small_cube = Manifold::cube(Vec3::splat(1.0), true).translate(offset);
            let removed = small_cube.minkowski_difference(&cutter.scale(Vec3::splat(3.0)));
            if removed.status() != Error::NoError || !removed.is_empty() {
                failures.push(format!(
                    "rotation {rotation} small cube offset {}: status {:?}, volume {}",
                    offset.x,
                    removed.status(),
                    removed.volume()
                ));
            }
        }
    }

    // The hull equivalence also holds for a convex base with non-axis-aligned
    // faces.
    let tetrahedron = Manifold::tetrahedron()
        .scale(Vec3::splat(5.0))
        .rotate(17.0, 23.0, 11.0)
        .translate(Vec3::new(-7.0, 3.0, 2.0));
    let cutter = cross.scale(Vec3::splat(0.2));
    let expected = tetrahedron.minkowski_difference(&cutter.convex_hull());
    let result = tetrahedron.minkowski_difference(&cutter);
    if expected.is_empty() {
        failures.push("tetrahedron: expected (hull cutter) is empty".to_string());
    }
    if let Err(e) = same_solid(&result, &expected) {
        failures.push(format!("tetrahedron: {e}"));
    }
    finish("ConvexNonConvexMinkowskiDifference", failures);
}

/// C++ TEST(Boolean, MinkowskiSumTranslatedComponents) — sums of box unions
/// that need not contain the origin, against the union of all box sums, in
/// both operand orders.
#[test]
fn test_cpp_minkowski_sum_translated_components() {
    let mut failures = Vec::new();
    let inputs = translated_component_inputs();
    let pairs = [(0, 0), (1, 0), (1, 1), (2, 3), (4, 1), (2, 5), (2, 6)];
    let first_offset = Vec3::new(2.0, -3.0, 1.0);
    for (x, y) in pairs {
        for offset in [Vec3::splat(0.0), Vec3::new(10.0, -7.0, 3.0)] {
            let label = format!(
                "operands {x}, {y} offset {}, {}, {}",
                offset.x, offset.y, offset.z
            );
            let first = make_solid(&inputs[x]).translate(first_offset);
            let second = make_solid(&inputs[y]).translate(offset);
            let expected =
                make_solid(&box_sums(&inputs[x], &inputs[y])).translate(first_offset + offset);
            if let Err(e) = same_solid(&first.minkowski_sum(&second), &expected) {
                failures.push(format!("{label} first ⊕ second: {e}"));
            }
            if let Err(e) = same_solid(&second.minkowski_sum(&first), &expected) {
                failures.push(format!("{label} second ⊕ first: {e}"));
            }
            // The operands themselves are untouched.
            if let Err(e) = same_solid(&first, &make_solid(&inputs[x]).translate(first_offset)) {
                failures.push(format!("{label} first changed: {e}"));
            }
            if let Err(e) = same_solid(&second, &make_solid(&inputs[y]).translate(offset)) {
                failures.push(format!("{label} second changed: {e}"));
            }
        }
    }
    finish("MinkowskiSumTranslatedComponents", failures);
}

/// C++ TEST(Boolean, MinkowskiDifferenceEnclosingNonConvexCutter) — a
/// non-convex cutter that fits in no component erodes the base to nothing.
#[test]
fn test_cpp_minkowski_difference_enclosing_non_convex_cutter() {
    let mut failures = Vec::new();
    let small_base = &Manifold::cube(Vec3::splat(1.0), true)
        + &Manifold::cube(Vec3::splat(0.5), false).translate(Vec3::splat(0.25));
    let cutter = cross().scale(Vec3::splat(3.0));
    // The cutter cannot fit in either component, although the disconnected
    // base's overall bounding box is larger than the cutter in every axis.
    let disconnected =
        &small_base.translate(Vec3::splat(-10.0)) + &small_base.translate(Vec3::splat(10.0));
    for (name, base) in [("small", &small_base), ("disconnected", &disconnected)] {
        for offset in [Vec3::splat(0.0), Vec3::new(12.0, -7.0, 3.0)] {
            let label = format!("{name} base offset {}", offset.x);
            let input = base.translate(offset);
            let result = input.minkowski_difference(&cutter);
            if result.status() != Error::NoError {
                failures.push(format!("{label}: status {:?}", result.status()));
            }
            if !result.is_empty() || result.volume() != 0.0 {
                failures.push(format!(
                    "{label}: not empty, volume {} ({} tris)",
                    result.volume(),
                    result.num_tri()
                ));
            }
            if (input.volume() - base.volume()).abs() > 1e-12 {
                failures.push(format!(
                    "{label}: input volume {} vs base {}",
                    input.volume(),
                    base.volume()
                ));
            }
        }
    }
    finish("MinkowskiDifferenceEnclosingNonConvexCutter", failures);
}

/// C++ TEST(Boolean, MinkowskiDifferenceDistributesOverCutterUnion) — eroding
/// by a union of cutters is the intersection of the erosions by each, and the
/// result keeps the base's property channels, not the cutter's.
#[test]
fn test_cpp_minkowski_difference_distributes_over_cutter_union() {
    let mut failures = Vec::new();
    let first = Manifold::cube(Vec3::new(1.0, 0.25, 0.25), true);
    let second = Manifold::cube(Vec3::new(0.25, 0.5, 0.25), true);
    let solid = &Manifold::cube(Vec3::splat(4.0), true)
        + &Manifold::cube(Vec3::splat(2.0), true).translate(Vec3::splat(2.0));
    let hollow = &Manifold::cube(Vec3::splat(6.0), true) - &Manifold::cube(Vec3::splat(2.0), true);
    for (name, shape) in [("solid", &solid), ("hollow", &hollow)] {
        // Upstream's SetProperties(n, nullptr): n zero-filled channels.
        let base = shape.set_properties(2, |_, _, _| {});
        for offset in [Vec3::splat(0.0), Vec3::new(0.125, -0.0625, 0.03125)] {
            let label = format!("{name} offset {}, {}, {}", offset.x, offset.y, offset.z);
            let cutter = (&first + &second)
                .translate(offset)
                .set_properties(5, |_, _, _| {});
            // Sweeping a union of cutters is the union of their sweeps. Convex
            // cutter calls use the separate per-face/all-vertices hull path.
            let expected = &base.minkowski_difference(&first.translate(offset))
                ^ &base.minkowski_difference(&second.translate(offset));
            let actual = base.minkowski_difference(&cutter);
            if expected.is_empty() {
                failures.push(format!("{label}: expected is empty"));
            }
            if let Err(e) = same_solid(&actual, &expected) {
                failures.push(format!("{label}: {e}"));
            }
            if actual.num_prop() != expected.num_prop() || actual.num_prop() != 2 {
                failures.push(format!(
                    "{label}: num_prop actual {} expected {} (want 2)",
                    actual.num_prop(),
                    expected.num_prop()
                ));
            }
            if cutter.num_prop() != 5 {
                failures.push(format!("{label}: cutter num_prop {}", cutter.num_prop()));
            }
        }
    }
    finish("MinkowskiDifferenceDistributesOverCutterUnion", failures);
}

/// C++ TEST(Boolean, MinkowskiDifferenceEmptyBase) — eroding nothing leaves
/// nothing, whatever the cutter.
///
/// Upstream also asserts `result.OriginalID() == base.OriginalID()`. Kept: in
/// this port every empty manifold reports original ID -1, so the check says
/// the result carries no mesh identity, and it fails when the cutter (a mesh
/// with an ID) comes back instead. Upstream's fourth base is
/// `Manifold().SetProperties(2, nullptr)`, which there gives an empty with 2
/// channels; this port's `set_properties` returns an empty input unchanged,
/// so that base has 0 channels here and the NumProp check compares 0 with 0.
#[test]
fn test_cpp_minkowski_difference_empty_base() {
    let mut failures = Vec::new();
    let cube = Manifold::cube(Vec3::splat(1.0), false);
    let components = &cube + &cube.translate(Vec3::new(4.0, 0.0, 0.0));
    let bases = [
        Manifold::empty(),
        &cube - &cube,
        (&cube - &cube)
            .translate(Vec3::new(3.0, -2.0, 5.0))
            .rotate(30.0, 45.0, 60.0),
        Manifold::empty()
            .set_properties(2, |_, _, _| {})
            .as_original(),
    ];
    let cutters = [cube.clone(), cross(), components, Manifold::empty()];
    for (i, base) in bases.iter().enumerate() {
        assert!(base.is_empty(), "base {i} is not empty");
        for (j, cutter) in cutters.iter().enumerate() {
            let result = base.minkowski_difference(cutter);
            let ok = result.status() == Error::NoError
                && result.is_empty()
                && result.num_vert() == 0
                && result.num_tri() == 0
                && result.volume() == 0.0
                && result.num_prop() == base.num_prop()
                && result.original_id() == base.original_id();
            if !ok {
                failures.push(format!(
                    "base {i}, cutter {j}: status {:?}, empty {}, {} verts, {} tris, \
                     volume {}, num_prop {} (base {}), original_id {} (base {})",
                    result.status(),
                    result.is_empty(),
                    result.num_vert(),
                    result.num_tri(),
                    result.volume(),
                    result.num_prop(),
                    base.num_prop(),
                    result.original_id(),
                    base.original_id()
                ));
            }
        }
    }
    finish("MinkowskiDifferenceEmptyBase", failures);
}

/// Not an upstream port: `try_dilate_by_convex`'s solid leaf had the same
/// unshifted seed as `minkowski.rs`. An L of two boxes dilated by a unit cube
/// that does not contain the origin must be exactly the union of the box
/// sums; the zero offset is the control where the seed is harmless.
#[test]
fn try_dilate_by_convex_with_a_tool_off_the_origin_is_the_box_sum() {
    let mut failures = Vec::new();
    let l_boxes: Vec<Aabb> = vec![([0., 0., 0.], [2., 1., 1.]), ([0., 0., 0.], [1., 2., 1.])];
    let unit: Vec<Aabb> = vec![([0., 0., 0.], [1., 1., 1.])];
    let solid = make_solid(&l_boxes);
    for offset in [Vec3::splat(0.0), Vec3::new(10.0, -7.0, 3.0)] {
        let label = format!("offset {}, {}, {}", offset.x, offset.y, offset.z);
        let tool = make_solid(&unit).translate(offset);
        let expected = make_solid(&box_sums(&l_boxes, &unit)).translate(offset);
        match solid.try_dilate_by_convex(&tool, None, None) {
            None => failures.push(format!("{label}: declined (None)")),
            Some(actual) => {
                if let Err(e) = same_solid(&actual, &expected) {
                    failures.push(format!("{label}: {e}"));
                }
            }
        }
    }
    finish("try_dilate_by_convex off-origin tool", failures);
}

/// Not an upstream port: exact pins for the newly correct convex ⊖ non-convex
/// output (upstream #1971), so a later change that moves it is caught. The
/// v3.5.4 port returned an empty mesh here (it eroded the cross by the cube).
/// The box is exact; its surface keeps extra coplanar vertices from the
/// per-triangle hulls (23 verts / 42 tris unrotated, 20 / 36 at 90°).
#[test]
fn convex_base_eroded_by_the_cross_is_pinned() {
    let cube = Manifold::cube(Vec3::splat(10.0), true);
    for (rotation, verts, tris, lo, hi) in [
        (
            0.0,
            23,
            42,
            Vec3::new(-3.0, -4.0, -4.5),
            Vec3::new(3.0, 4.0, 4.5),
        ),
        (
            90.0,
            20,
            36,
            Vec3::new(-4.0, -3.0, -4.5),
            Vec3::new(4.0, 3.0, 4.5),
        ),
    ] {
        let eroded = cube.minkowski_difference(&cross().rotate(0.0, 0.0, rotation));
        assert_eq!(eroded.status(), Error::NoError, "rotation {rotation}");
        assert_eq!(eroded.num_vert(), verts, "rotation {rotation}");
        assert_eq!(eroded.num_tri(), tris, "rotation {rotation}");
        assert_eq!(eroded.volume(), 432.0, "rotation {rotation}");
        assert_eq!(eroded.surface_area(), 348.0, "rotation {rotation}");
        assert_eq!(eroded.genus(), 0, "rotation {rotation}");
        let bbox = eroded.as_impl().bbox;
        assert_eq!((bbox.min, bbox.max), (lo, hi), "rotation {rotation}");
    }
}

/// Not an upstream port: exact pins for outputs the seeding fix (upstream
/// #1969, #2012) made correct, each against its exact solid. The v3.5.4 port
/// gave 9 (not 8) for the cube pair, 19 (not 16) for both L sums, 610 (not
/// 864) for the separated pair, and left the whole 1.109375 base for the
/// enclosing cutter.
#[test]
fn seeded_sums_and_erosions_are_pinned() {
    // (name, result, verts, tris, volume, genus)
    let offset = Vec3::new(10.0, -7.0, 3.0);
    let unit = Manifold::cube(Vec3::splat(1.0), false);
    let inputs = translated_component_inputs();
    let l = make_solid(&inputs[1]);
    let small_base = &Manifold::cube(Vec3::splat(1.0), true)
        + &Manifold::cube(Vec3::splat(0.5), false).translate(Vec3::splat(0.25));
    let cases = [
        // Convex ⊕ convex off the origin: the hull alone, no seed.
        (
            "cube ⊕ cube at (10,-7,3)",
            unit.minkowski_sum(&unit.translate(offset)),
            8,
            12,
            7.999999999999999,
            0,
        ),
        // Non-convex ⊕ convex off the origin: the L translated onto the cube.
        (
            "L ⊕ cube at (10,-7,3)",
            l.minkowski_sum(&unit.translate(offset)),
            88,
            172,
            16.0,
            0,
        ),
        (
            "L try_dilate_by_convex cube at (10,-7,3)",
            l.try_dilate_by_convex(&unit.translate(offset), None, None)
                .expect("non-convex ⊕ convex applies"),
            26,
            48,
            15.999999999999998,
            0,
        ),
        // Non-convex pairs: per-component seeds both ways round.
        ("L ⊕ L", l.minkowski_sum(&l), 237, 470, 26.0, 0),
        (
            "two cubes ⊕ two 5-cubes (four separate boxes)",
            make_solid(&inputs[2]).minkowski_sum(&make_solid(&inputs[3])),
            665,
            1314,
            864.0,
            -3,
        ),
        (
            "enclosing cutter erodes everything",
            small_base.minkowski_difference(&cross().scale(Vec3::splat(3.0))),
            0,
            0,
            0.0,
            1,
        ),
    ];
    for (name, result, verts, tris, volume, genus) in cases {
        assert_eq!(result.status(), Error::NoError, "{name}");
        assert_eq!(
            (
                result.num_vert(),
                result.num_tri(),
                result.volume(),
                result.genus()
            ),
            (verts, tris, volume, genus),
            "{name}: (verts, tris, volume, genus)"
        );
    }
}

/// The hollow box of `seeded_solids_plus_a_tool_off_the_origin_are_pinned`:
/// a 6-cube with corner at the origin, less a centred 2-cube cavity.
fn hollow_box() -> Manifold {
    &Manifold::cube(Vec3::splat(6.0), false)
        - &Manifold::cube(Vec3::splat(2.0), false).translate(Vec3::splat(2.0))
}

/// Not an upstream port: solids with more than one boundary component (two
/// separated unit cubes; a hollow box) ⊕ a unit cube translated off the
/// origin, through `minkowski_sum` in both operand orders and through
/// `try_dilate_by_convex`. Each component needs the seed moved onto the tool,
/// and the cavity must come out shrunk, not filled.
///
/// The hollow box's expected solid, by hand: the box is [0,6]³ minus the
/// cavity [2,4]³, and the tool is [0,1]³ + t with t = (10,-7,3). The outside
/// grows to [0,7]³ + t. A point x is missed by the sum exactly when x - tool,
/// the box [x-t-1, x-t] on each axis, lies wholly in the cavity, i.e. when
/// x - t ∈ [3,4] on every axis: the cavity shrinks by the tool's extent (1)
/// on each axis, from its low side, to [3,4]³ + t. So the sum is the 7-cube
/// minus a unit cube, volume 343 - 1 = 342, genus -1 (two surfaces).
#[test]
fn seeded_solids_plus_a_tool_off_the_origin_are_pinned() {
    let mut failures = Vec::new();
    let offset = Vec3::new(10.0, -7.0, 3.0);
    let tool = Manifold::cube(Vec3::splat(1.0), false).translate(offset);
    let unit: Vec<Aabb> = vec![([0., 0., 0.], [1., 1., 1.])];
    let two_cubes: Vec<Aabb> = translated_component_inputs()[2].clone();
    let hollow_expected = &Manifold::cube(Vec3::splat(7.0), false).translate(offset)
        - &Manifold::cube(Vec3::splat(1.0), false).translate(Vec3::splat(3.0) + offset);
    // (name, solid, expected, pins for (sum, reversed sum, dilate) as
    // (verts, tris, volume, genus))
    type Pin = (usize, usize, f64, i32);
    let cases: [(&str, Manifold, Manifold, [Pin; 3]); 2] = [
        (
            "two cubes",
            make_solid(&two_cubes),
            make_solid(&box_sums(&two_cubes, &unit)).translate(offset),
            [
                (112, 216, 15.999999999999998, -1),
                (112, 216, 15.999999999999998, -1),
                (18, 28, 16.0, -1),
            ],
        ),
        (
            "hollow box",
            hollow_box(),
            hollow_expected,
            [
                (82, 156, 342.0, -1),
                (82, 156, 342.0, -1),
                (68, 128, 342.0, -1),
            ],
        ),
    ];
    for (name, solid, expected, pins) in cases {
        let dilated = solid.try_dilate_by_convex(&tool, None, None);
        if dilated.is_none() {
            failures.push(format!("{name}: try_dilate_by_convex declined (None)"));
        }
        let results = [
            ("solid ⊕ tool", Some(solid.minkowski_sum(&tool))),
            ("tool ⊕ solid", Some(tool.minkowski_sum(&solid))),
            ("try_dilate_by_convex", dilated),
        ];
        for ((how, result), pin) in results.into_iter().zip(pins) {
            let Some(result) = result else { continue };
            if let Err(e) = same_solid(&result, &expected) {
                failures.push(format!("{name} {how}: {e}"));
            }
            let got = (
                result.num_vert(),
                result.num_tri(),
                result.volume(),
                result.genus(),
            );
            if got != pin {
                failures.push(format!(
                    "{name} {how}: (verts, tris, volume, genus) {got:?} pinned {pin:?}"
                ));
            }
        }
    }
    finish("seeded solids ⊕ off-origin tool", failures);
}

/// Not an upstream port: the L ⊕ a unit cube with a corner at the origin, so
/// the origin lies exactly on the tool's boundary. `sum_seed_offset` counts
/// that as containing the origin and keeps the unshifted seed (which does lie
/// in the sum here), so this result is the same as before the seeding fix,
/// bit for bit. It must not move: a change to the seed rule that shifts
/// boundary cases shows up here first.
#[test]
fn l_plus_cube_with_the_origin_on_its_corner_is_pinned() {
    let l = make_solid(&translated_component_inputs()[1]);
    let tool = Manifold::cube(Vec3::splat(1.0), false);
    let sum = l.minkowski_sum(&tool);
    assert_eq!(sum.status(), Error::NoError);
    assert_eq!(
        (sum.num_vert(), sum.num_tri(), sum.volume(), sum.genus()),
        (90, 176, 16.0, 0)
    );
    let expected = make_solid(&box_sums(
        &translated_component_inputs()[1],
        &[([0., 0., 0.], [1., 1., 1.])],
    ));
    same_solid(&sum, &expected).unwrap_or_else(|e| panic!("L ⊕ cube: {e}"));
}

/// Not an upstream port: a non-convex erosion whose cutter carries property
/// channels with seams (normals split at its sharp edges, so it has more
/// property vertices than vertices). The cutter's seed copies are stripped of
/// their channels, so the result keeps the base's 2 channels and is the same
/// solid, with the same counts, as eroding by the bare cutter.
#[test]
fn erosion_by_a_cutter_with_property_seams_keeps_the_base_channels() {
    let base = (&Manifold::cube(Vec3::splat(4.0), true)
        + &Manifold::cube(Vec3::splat(2.0), true).translate(Vec3::splat(2.0)))
        .set_properties(2, |new, pos, _| {
            new[0] = pos.x;
            new[1] = pos.y + pos.z;
        });
    let bare = cross().scale(Vec3::splat(0.2));
    let cutter = bare.calculate_normals(0, 60.0);
    assert_eq!(base.num_prop(), 2);
    assert!(
        cutter.num_prop() >= 3,
        "cutter num_prop {}",
        cutter.num_prop()
    );
    assert!(
        cutter.num_prop_vert() > cutter.num_vert(),
        "cutter has no property seams: {} prop verts, {} verts",
        cutter.num_prop_vert(),
        cutter.num_vert()
    );
    let with_props = base.minkowski_difference(&cutter);
    let without = base.minkowski_difference(&bare);
    assert_eq!(with_props.status(), Error::NoError);
    assert!(!with_props.is_empty());
    assert_eq!(with_props.num_prop(), 2);
    assert_eq!(
        (
            with_props.num_vert(),
            with_props.num_tri(),
            with_props.genus()
        ),
        (without.num_vert(), without.num_tri(), without.genus())
    );
    same_solid(&with_props, &without).unwrap_or_else(|e| panic!("props vs bare: {e}"));
    // (cutter num_prop, verts, prop verts; result verts, tris, volume, genus)
    assert_eq!(
        (
            cutter.num_prop(),
            cutter.num_vert(),
            cutter.num_prop_vert(),
            with_props.num_vert(),
            with_props.num_tri(),
            with_props.volume(),
            with_props.genus()
        ),
        (3, 28, 76, 756, 1508, 47.184000000000005, 0)
    );
}
