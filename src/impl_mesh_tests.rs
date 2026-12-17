use super::*;
use crate::linalg::{Mat3x4, Vec3};

#[test]
fn test_next_halfedge() {
    assert_eq!(next_halfedge(0), 1);
    assert_eq!(next_halfedge(1), 2);
    assert_eq!(next_halfedge(2), 0);
    assert_eq!(next_halfedge(3), 4);
    assert_eq!(next_halfedge(5), 3);
}

#[test]
fn test_tetrahedron() {
    let m = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    assert_eq!(m.num_vert(), 4);
    assert_eq!(m.num_tri(), 4);
    assert_eq!(m.num_edge(), 6);
    assert!(m.is_manifold(), "Tetrahedron should be manifold");
    assert!(m.is_2_manifold(), "Tetrahedron should be 2-manifold");
}

#[test]
fn test_cube() {
    let m = ManifoldImpl::cube(&Mat3x4::identity());
    assert_eq!(m.num_vert(), 8);
    assert_eq!(m.num_tri(), 12);
    assert_eq!(m.num_edge(), 18);
    assert!(m.is_manifold(), "Cube should be manifold");
    assert!(m.is_2_manifold(), "Cube should be 2-manifold");
}

#[test]
fn test_octahedron() {
    let m = ManifoldImpl::octahedron(&Mat3x4::identity());
    assert_eq!(m.num_vert(), 6);
    assert_eq!(m.num_tri(), 8);
    assert_eq!(m.num_edge(), 12);
    assert!(m.is_manifold(), "Octahedron should be manifold");
    assert!(m.is_2_manifold(), "Octahedron should be 2-manifold");
}

#[test]
fn test_cube_bbox() {
    let m = ManifoldImpl::cube(&Mat3x4::identity());
    assert!((m.bbox.min.x - 0.0).abs() < 1e-10);
    assert!((m.bbox.min.y - 0.0).abs() < 1e-10);
    assert!((m.bbox.min.z - 0.0).abs() < 1e-10);
    assert!((m.bbox.max.x - 1.0).abs() < 1e-10);
    assert!((m.bbox.max.y - 1.0).abs() < 1e-10);
    assert!((m.bbox.max.z - 1.0).abs() < 1e-10);
}

#[test]
fn test_tetrahedron_symmetric() {
    let m = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    // Tetrahedron is centered about origin with vertices at distance sqrt(3)
    for v in &m.vert_pos {
        let dist2 = v.x * v.x + v.y * v.y + v.z * v.z;
        assert!(
            (dist2 - 3.0).abs() < 1e-10,
            "Expected dist^2=3, got {}",
            dist2
        );
    }
}

#[test]
fn test_cube_transform() {
    use crate::linalg::{mat4_to_mat3x4, translation_matrix};
    let t = mat4_to_mat3x4(translation_matrix(Vec3::new(1.0, 2.0, 3.0)));
    let m = ManifoldImpl::cube(&t);
    assert!((m.bbox.min.x - 1.0).abs() < 1e-10);
    assert!((m.bbox.min.y - 2.0).abs() < 1e-10);
    assert!((m.bbox.min.z - 3.0).abs() < 1e-10);
    assert!((m.bbox.max.x - 2.0).abs() < 1e-10);
    assert!((m.bbox.max.y - 3.0).abs() < 1e-10);
    assert!((m.bbox.max.z - 4.0).abs() < 1e-10);
}

#[test]
fn for_vert_closes_only_the_selected_fan_in_callback_order() {
    let mut m = ManifoldImpl::new();
    m.vert_pos.resize(7, Vec3::new(0.0, 0.0, 0.0));
    // Two tetrahedra sharing only vertex zero. Each fan closes separately.
    let mut triangles = Vec::new();
    for a in [1, 4] {
        triangles.extend([
            IVec3::new(0, a, a + 1),
            IVec3::new(0, a + 1, a + 2),
            IVec3::new(0, a + 2, a),
            IVec3::new(a, a + 2, a + 1),
        ]);
    }
    m.create_halfedges(&triangles, &[]);
    assert!(m.is_manifold());
    assert!(
        !m.is_2_manifold(),
        "the two fans at vertex zero are disconnected"
    );
    for base in [0, 12] {
        let mut order = Vec::new();
        m.for_vert(base, |i| order.push(i));
        assert_eq!(order, [base + 6, base + 3, base]);
    }
}

#[test]
fn for_vert_stops_at_invalid_links_and_rejects_invalid_starts() {
    let mut m = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    let first = next_halfedge(m.halfedge[0].paired_halfedge) as usize;
    m.halfedge[first].paired_halfedge = i32::MAX;
    let mut order = Vec::new();
    m.for_vert(0, |i| order.push(i));
    assert_eq!(order, [first]);
    m.for_vert(usize::MAX, |i| order.push(i));
    m.halfedge[0].start_vert = -1;
    m.for_vert(0, |i| order.push(i));
    assert_eq!(order, [first]);
}

#[test]
fn for_vert_visits_every_outgoing_edge_once_on_a_cube() {
    let m = ManifoldImpl::cube(&Mat3x4::identity());
    for (start, h) in m.halfedge.iter().enumerate() {
        let mut visited = Vec::new();
        m.for_vert(start, |i| visited.push(i));
        assert_eq!(visited.last(), Some(&start));
        visited.sort_unstable();
        let expected: Vec<_> = m
            .halfedge
            .iter()
            .enumerate()
            .filter_map(|(i, e)| (e.start_vert == h.start_vert).then_some(i))
            .collect();
        assert_eq!(visited, expected);
    }
}

#[test]
fn test_create_halfedges_simple() {
    // Simple triangle
    let mut m = ManifoldImpl::new();
    m.vert_pos = vec![
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    ];
    // A tetrahedron has 4 triangles and 12 halfedges
    // Let's do a single triangle (not manifold, just for halfedge construction)
    let tri = vec![IVec3::new(0, 1, 2)];
    m.create_halfedges(&tri, &[]);
    assert_eq!(m.halfedge.len(), 3);
    // Single triangle -- no pairs, so all pairedHalfedge should be -1
    // (no paired halfedges available)
}

/// mesh_id_transform mirrors C++ `std::map<int, Relation>`: iteration must be
/// ordered by mesh ID. increment_mesh_ids relies on that order to assign fresh
/// IDs ascending by old ID; with an unordered map the old->new mapping permutes
/// with hasher state, which made 15 boolean tests fail only in full parallel
/// suite runs.
#[test]
fn test_increment_mesh_ids_preserves_id_order() {
    use crate::types::{Relation, TriRef};
    let mut m = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    m.mesh_relation.mesh_id_transform.clear();
    for &(id, orig) in &[(9, 900), (2, 200), (5, 500)] {
        m.mesh_relation.mesh_id_transform.insert(
            id,
            Relation {
                original_id: orig,
                ..Default::default()
            },
        );
    }
    m.mesh_relation.tri_ref = vec![
        TriRef {
            mesh_id: 5,
            original_id: 500,
            face_id: 0,
            coplanar_id: 0,
        },
        TriRef {
            mesh_id: 2,
            original_id: 200,
            face_id: 1,
            coplanar_id: 1,
        },
        TriRef {
            mesh_id: 9,
            original_id: 900,
            face_id: 2,
            coplanar_id: 2,
        },
        TriRef {
            mesh_id: 2,
            original_id: 200,
            face_id: 3,
            coplanar_id: 3,
        },
    ];
    m.increment_mesh_ids();

    let new_ids: Vec<i32> = m.mesh_relation.mesh_id_transform.keys().copied().collect();
    assert_eq!(new_ids.len(), 3);
    assert_eq!(new_ids[1], new_ids[0] + 1, "fresh IDs must be consecutive");
    assert_eq!(new_ids[2], new_ids[0] + 2, "fresh IDs must be consecutive");
    let originals: Vec<i32> = m
        .mesh_relation
        .mesh_id_transform
        .values()
        .map(|r| r.original_id)
        .collect();
    assert_eq!(
        originals,
        vec![200, 500, 900],
        "fresh IDs must be assigned in ascending old-ID order (C++ std::map)"
    );
    assert_eq!(m.mesh_relation.tri_ref[1].mesh_id, new_ids[0]);
    assert_eq!(m.mesh_relation.tri_ref[3].mesh_id, new_ids[0]);
    assert_eq!(m.mesh_relation.tri_ref[0].mesh_id, new_ids[1]);
    assert_eq!(m.mesh_relation.tri_ref[2].mesh_id, new_ids[2]);
}

#[test]
fn invalid_pair_indices_are_rejected_without_panicking() {
    let mut mesh = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    for bad in [mesh.halfedge.len() as i32, -2, i32::MIN, i32::MAX] {
        mesh.halfedge[0].paired_halfedge = bad;
        assert!(!mesh.is_manifold());
        assert!(!mesh.is_2_manifold());
    }
}

#[test]
fn pairing_distinguishes_removed_triangles_from_partial_removal() {
    let mut mesh = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    let removed = Halfedge {
        start_vert: -1,
        end_vert: -1,
        paired_halfedge: -1,
        prop_vert: 42,
    };
    mesh.halfedge.extend([removed; 3]);
    assert!(mesh.is_manifold());
    assert!(mesh.is_2_manifold());
    mesh.halfedge.pop();
    assert!(!mesh.is_manifold());
    mesh.halfedge.push(removed);
    mesh.halfedge[0] = removed;
    assert!(!mesh.is_manifold());
}

#[test]
fn reciprocal_links_cannot_hide_negative_vertices() {
    let mut mesh = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    let partner = mesh.halfedge[0].paired_halfedge as usize;
    mesh.halfedge[0].start_vert = -2;
    mesh.halfedge[partner].end_vert = -2;
    assert!(!mesh.is_manifold());
}

#[test]
fn triangle_rejects_disconnected_edges_with_reciprocal_partners() {
    let mut mesh = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    // Reverse one pair together. Pairing survives, both triangle cycles break.
    let p = mesh.halfedge[0].paired_halfedge as usize;
    for i in [0, p] {
        let edge = &mut mesh.halfedge[i];
        std::mem::swap(&mut edge.start_vert, &mut edge.end_vert);
    }
    assert!(!mesh.is_manifold());
}

#[test]
fn triangle_rejects_vertex_past_buffer_even_when_all_links_agree() {
    let mut mesh = ManifoldImpl::tetrahedron(&Mat3x4::identity());
    mesh.vert_pos.pop();
    assert!(!mesh.is_manifold());
    assert!(!mesh.is_2_manifold());
}

fn separate_tetrahedra() -> ManifoldImpl {
    let mut m = ManifoldImpl::new();
    m.vert_pos.resize(9, Vec3::new(0.0, 0.0, 0.0));
    let mut triangles = Vec::new();
    for a in [0, 4] {
        triangles.extend([
            IVec3::new(a, a + 1, a + 2),
            IVec3::new(a, a + 2, a + 3),
            IVec3::new(a, a + 3, a + 1),
            IVec3::new(a + 1, a + 3, a + 2),
        ]);
    }
    m.create_halfedges(&triangles, &[]);
    m
}

#[test]
fn strict_topology_accepts_separate_shells_and_unused_positions() {
    assert!(separate_tetrahedra().is_2_manifold());
}

#[test]
fn strict_topology_rejects_duplicate_edges_even_with_connected_fans() {
    let mut m = separate_tetrahedra();
    // Identify edge 4->5 with 0->1. Cross-pair the copies to join each
    // endpoint's two fans, isolating the duplicate-edge check.
    for h in &mut m.halfedge {
        for v in [&mut h.start_vert, &mut h.end_vert] {
            if matches!(*v, 4 | 5) {
                *v -= 4;
            }
        }
    }
    let a = m.halfedge[0].paired_halfedge as usize;
    let b = m.halfedge[12].paired_halfedge as usize;
    crate::edge_op::pair_up(&mut m.halfedge, 0, b);
    crate::edge_op::pair_up(&mut m.halfedge, 12, a);
    assert!(m.is_manifold());
    for start in [0, a] {
        let mut visits = 0;
        m.for_vert(start, |_| visits += 1);
        assert_eq!(visits, 6);
    }
    assert!(!m.is_2_manifold());
}

#[test]
fn strict_topology_exhausts_four_oriented_faces_on_four_vertices() {
    // Each face has eight choices (four vertex triples, two orientations).
    // Repetition is allowed in the input. A strict mesh needs all twelve directed edges exactly
    // once. The only possibilities are the two tetrahedron orientations,
    // in any of 4! orders. Build links independently of create_halfedges.
    let faces = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]];
    let mut m = ManifoldImpl::new();
    m.vert_pos.resize(4, Vec3::new(0.0, 0.0, 0.0));
    let mut accepted = 0;
    for code in 0usize..4096 {
        m.halfedge.clear();
        let mut mask = 0;
        let mut same_orientation = true;
        for shift in [0, 3, 6, 9] {
            let choice = (code >> shift) & 7;
            mask |= 1usize << (choice & 3);
            same_orientation &= choice & 4 == code & 4;
            let mut tri = faces[choice & 3];
            if choice & 4 != 0 {
                tri.swap(1, 2);
            }
            for k in 0..3 {
                m.halfedge.push(Halfedge {
                    start_vert: tri[k],
                    end_vert: tri[(k + 1) % 3],
                    paired_halfedge: -1,
                    prop_vert: -1,
                });
            }
        }
        for i in 0..12 {
            let h = m.halfedge[i];
            if h.paired_halfedge < 0 {
                if let Some(j) = m.halfedge.iter().position(|p| {
                    p.paired_halfedge < 0
                        && p.start_vert == h.end_vert
                        && p.end_vert == h.start_vert
                }) {
                    m.halfedge[i].paired_halfedge = j as i32;
                    m.halfedge[j].paired_halfedge = i as i32;
                }
            }
        }
        let ok = m.is_2_manifold();
        assert_eq!(ok, mask == 15 && same_orientation, "face code {code:o}");
        accepted += usize::from(ok);
    }
    assert_eq!(accepted, 48);
}

#[test]
fn strict_topology_ignores_wholly_removed_buffers() {
    let mut m = ManifoldImpl::new();
    assert!(m.is_2_manifold());
    m.halfedge.resize(
        6,
        Halfedge {
            start_vert: -1,
            end_vert: -1,
            paired_halfedge: -1,
            prop_vert: 0,
        },
    );
    assert!(m.is_2_manifold());
}
