//! Tangent rows must follow the same face selection and permutation as vertex indices.
use manifold_rust::linalg::Vec3;
use manifold_rust::manifold::Manifold;
use manifold_rust::types::Error;

#[test]
fn short_tangent_buffer_is_rejected() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    gl.halfedge_tangent = vec![0.0; 4];
    assert_eq!(
        Manifold::from_mesh_gl64(&gl).status(),
        Error::InvalidTangents
    );
}

#[test]
fn soup_with_tangents_can_be_reflected() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    let old = gl.vert_properties.clone();
    gl.vert_properties.clear();
    for (i, index) in gl.tri_verts.iter_mut().enumerate() {
        let a = *index as usize * 3;
        gl.vert_properties.extend_from_slice(&old[a..a + 3]);
        *index = i as u64;
    }
    gl.halfedge_tangent = vec![0.0; 4 * gl.tri_verts.len()];
    let soup = Manifold::from_mesh_gl64_robust(&gl);
    assert_eq!(soup.status(), Error::NoError);
    let mirrored = soup.mirror(Vec3::new(1.0, 0.0, 0.0));
    assert_eq!(mirrored.status(), Error::NoError);
    assert_eq!(mirrored.num_tri(), 4);
}

#[test]
fn tangents_follow_surviving_triangles_after_a_collapse() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    gl.halfedge_tangent = (0..12).flat_map(|i| [i as f64, 0., 0., 1.]).collect();
    let expected = Manifold::from_mesh_gl64(&gl).get_mesh_gl64(-1);
    gl.tri_verts.splice(0..0, [0, 0, 0]);
    gl.halfedge_tangent.splice(0..0, [-42.0; 12]);
    gl.run_index.clear();
    gl.face_id.clear();
    let merged = Manifold::from_mesh_gl64(&gl);
    assert_eq!(merged.status(), Error::NoError);
    let actual = merged.get_mesh_gl64(-1);
    assert_eq!(actual.tri_verts, expected.tri_verts);
    assert_eq!(actual.halfedge_tangent, expected.halfedge_tangent);
}

#[test]
fn export_groups_tangents_with_their_original_runs() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    gl.run_original_id = vec![80, 60, 40, 20];
    gl.run_index = vec![0, 3, 6, 9, 12];
    gl.run_transform.clear();
    gl.run_flags.clear();
    gl.face_id = vec![0, 1, 2, 3];
    gl.halfedge_tangent = (0..12).flat_map(|i| [i as f64, 0., 0., 1.]).collect();
    let m = Manifold::from_mesh_gl64(&gl);
    assert_eq!(m.status(), Error::NoError);
    let result = m.get_mesh_gl64(-1);
    assert_eq!(result.face_id, [3, 2, 1, 0]);
    for (tri, &id) in result.face_id.iter().enumerate() {
        for c in 0..3 {
            assert_eq!(
                result.halfedge_tangent[12 * tri + c * 4],
                (3 * id + c as u64) as f64
            );
        }
    }
}

#[test]
fn soup_drops_tangents_for_geometric_degeneracies() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    let old = gl.vert_properties.clone();
    gl.vert_properties.clear();
    for (i, index) in gl.tri_verts.iter_mut().enumerate() {
        let a = *index as usize * 3;
        gl.vert_properties.extend_from_slice(&old[a..a + 3]);
        *index = i as u64;
    }
    gl.tri_verts.splice(0..0, [12, 13, 14]);
    gl.vert_properties
        .extend([0., 0., 0., 1., 0., 0., 2., 0., 0.]);
    gl.halfedge_tangent = (0..15).flat_map(|i| [i as f64, 0., 0., 1.]).collect();
    gl.face_id.clear();
    gl.run_index.clear();
    let m = Manifold::from_mesh_gl64_robust(&gl);
    assert_eq!(m.status(), Error::NoError);
    let result = m.get_mesh_gl64(-1);
    assert_eq!(result.tri_verts.len(), 12);
    assert_eq!(result.halfedge_tangent, gl.halfedge_tangent[12..]);
    assert_eq!(m.mirror(Vec3::new(1., 0., 0.)).num_tri(), 4);
}

#[test]
fn mirror_pairs_and_properties_return_to_the_same_slots() {
    let mut gl = Manifold::tetrahedron().get_mesh_gl64(-1);
    gl.halfedge_tangent = (0..12).flat_map(|i| [i as f64, 2., 3., 1.]).collect();
    // Additional property distinguishes corner records from positions.
    gl.vert_properties = gl
        .vert_properties
        .chunks_exact(3)
        .enumerate()
        .flat_map(|(i, p)| [p[0], p[1], p[2], 10. + i as f64])
        .collect();
    gl.num_prop = 4;
    let mesh = Manifold::from_mesh_gl64(&gl);
    assert_eq!(mesh.status(), Error::NoError);
    let original = mesh.as_impl();
    let reflected = mesh.mirror(Vec3::new(1., 0., 0.));
    let reversed = reflected.as_impl();
    assert!(reversed.is_2_manifold());
    assert_eq!(reversed.halfedge.len(), 12);
    for (i, h) in reversed.halfedge.iter().enumerate() {
        let face = i / 3;
        let other = original.halfedge[3 * face + 2 - i % 3];
        let p = other.paired_halfedge as usize;
        assert_eq!(
            (h.start_vert, h.end_vert),
            (other.end_vert, other.start_vert)
        );
        assert_eq!(
            h.prop_vert,
            original.halfedge[3 * face + [0, 2, 1][i % 3]].prop_vert
        );
        assert_eq!(h.paired_halfedge as usize, 3 * (p / 3) + 2 - p % 3);
        assert_eq!(
            reversed.halfedge_tangent[i].x,
            -original.halfedge_tangent[p].x
        );
    }
    let restored = reflected.mirror(Vec3::new(1., 0., 0.));
    assert_eq!(restored.as_impl().halfedge, original.halfedge);
    assert_eq!(
        restored.as_impl().halfedge_tangent,
        original.halfedge_tangent
    );
    assert_eq!(restored.as_impl().properties, original.properties);
}
