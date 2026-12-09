// flat_shell_pins.rs — exact pins on three C++-ported cases whose output the
// Boolean's flat-component pass (boolean_flat_components.rs) changed. The
// tests they shadow (`validation::test_cpp_havocglass8_bool`,
// `complex::test_cpp_openscad_crash`, `boolean::test_cpp_simplify`) assert
// only what upstream asserts; these add what each result is now, so that a
// shell coming back, or a real component going, is caught. Each needs the
// C++ submodule's test models, like the tests it shadows.

use super::*;

/// Havocglass8 left minus right: the pass removes 7 detached shells (one
/// 1.5e-13 thick, six slabs 2.1e-7 to 1.55e-5 thick whose old verts lie on
/// their plane, all within the single-precision tolerance 1.66e-3), leaving
/// 164 triangles in 2 components (was 198 in 9, genus -7, volume
/// 2710898.00806383183).
#[test]
fn havocglass8_difference_keeps_only_its_two_solids() {
    let m1 = read_test_obj("Havocglass8_left.obj");
    let m2 = read_test_obj("Havocglass8_right.obj");
    let res = m1 - m2;
    assert_eq!(res.status(), crate::types::Error::NoError);
    assert_eq!(res.num_tri(), 164);
    assert_eq!(res.decompose().len(), 2);
    assert_eq!(res.genus(), 0);
    assert_eq!(res.volume(), 2710897.9975920869);
}

/// The OpenSCAD crash model unioned with itself shifted by 0.6 in y: the pass
/// removes 8 detached shells (7 of thickness 0, one 3.7e-6 thick carried by
/// new verts), leaving one component of 11734 triangles (was 11772 in 9,
/// genus 247).
#[test]
fn openscad_crash_union_is_one_component() {
    let m = read_test_obj("openscad-nonmanifold-crash.obj");
    let m2 = m.clone() + m.translate(Vec3::new(0.0, 0.6, 0.0));
    assert_eq!(m2.status(), crate::types::Error::NoError);
    assert_eq!(m2.num_tri(), 11734);
    assert_eq!(m2.decompose().len(), 1);
    assert_eq!(m2.genus(), 255);
}

/// Two refined unit cubes unioned along their shared face: the pass removes
/// 4 flat shells of 12 triangles (thickness 2.2e-16) on that face, leaving
/// the 2 x 1 x 1 box (was 1976 triangles in 5 components, area 10.24).
#[test]
fn union_of_refined_cubes_is_one_box() {
    let cube = Manifold::cube(Vec3::splat(1.0), false).refine(10);
    let result = cube.union(&cube.translate(Vec3::new(1.0, 0.0, 0.0)));
    assert_eq!(result.num_tri(), 1928);
    assert_eq!(result.decompose().len(), 1);
    assert_eq!(result.surface_area(), 10.0);
    assert_eq!(result.volume(), 2.0);
}
