// MeshGL conversion methods for Manifold
// Extracted from manifold.rs for file size management. This file holds every
// public import/export entry point and the import body; the export body
// (`get_mesh_gl_impl`) lives in manifold_meshgl_export.rs.
//
// The import/export bodies are generic over the mesh precision and index
// types, mirroring the C++ `Impl::Impl(const MeshGLP<Precision, I>&)` and
// `GetMeshGLImpl<Precision, I>` templates: the f32/u32 instantiation narrows
// exactly where the C++ float instantiation does, and the f64/u64
// instantiation is lossless into and out of the f64 kernel.

use super::Manifold;
use crate::impl_mesh::ManifoldImpl;
use crate::linalg::{IVec3, Mat3x4, Vec3};
use crate::types::import_indices::{self, Layout};
use crate::types::{MeshGL, MeshGL64, MeshGLP, MeshIndex, MeshPrecision};

/// Per-triangle references and relations the robust engine supplies for a
/// mesh it assembled ([`Manifold::from_mesh_gl64_robust_assembled`]).
pub(crate) struct AssembledRefs {
    pub tri_ref: Vec<crate::types::TriRef>,
    pub relations: std::collections::BTreeMap<i32, crate::types::Relation>,
}

/// How the import treats non-manifold connectivity.
#[derive(Clone, Copy, PartialEq, Eq)]
enum ImportMode {
    /// Reject with `Error::NotManifold` (existing behavior, byte-identical).
    Strict,
    /// Keep geometrically closed + orientable geometry as a triangle soup
    /// (`ManifoldImpl::is_soup`) for the robust boolean engine; reject only
    /// with `Error::NotClosed` when even that fails.
    AllowSoup,
}

impl Manifold {
    /// Import a single-precision mesh, matching C++ `Manifold(const MeshGL&)`.
    ///
    /// Provenance survives the import, as in the reference: each triangle
    /// keeps `mesh.face_id[tri]` (any caller-chosen value; many triangles may
    /// share one, coplanar or not), and each run keeps its
    /// `run_original_id`. When `run_original_id` is empty the whole mesh gets
    /// one freshly reserved ID; to know the ID up front, set
    /// `run_original_id = vec![Manifold::reserve_ids(1)]` and leave
    /// `run_index` empty. Booleans on both engines carry both through (the
    /// robust engine gives every output triangle the `TriRef` of the input
    /// triangle it is a piece of), and an exported
    /// mesh's `run_original_id[run]` and `face_id[tri]` name the input mesh
    /// and input face each output triangle lies on. [`Self::original_id`]
    /// stays -1 for an imported mesh (the input is the original, not this
    /// Manifold), and [`Self::as_original`] discards the face IDs.
    ///
    /// The imported [`Self::get_tolerance`] is `mesh.tolerance`, but at least
    /// `f32::EPSILON * bbox.scale()`: single-precision positions are only that
    /// exact, so Booleans treat smaller differences as rounding.
    pub fn from_mesh_gl(mesh: &MeshGL) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::Strict, false, None)
    }

    /// Import a double-precision mesh directly into the f64 kernel. Unlike
    /// [`Self::from_mesh_gl`], no narrowing occurs anywhere on this path:
    /// coordinates, run transforms, tangents, and tolerance are consumed at
    /// full f64 precision, matching C++ `Manifold(const MeshGL64&)`.
    /// Indices still truncate to 32 bits exactly as the C++ import's
    /// `uint32_t` casts do — the kernel indexes vertices with 32 bits.
    /// Face IDs and run original IDs are kept as in [`Self::from_mesh_gl`].
    pub fn from_mesh_gl64(mesh: &MeshGL64) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::Strict, false, None)
    }

    /// Import that accepts non-manifold geometry for the robust boolean
    /// engine. Manifold input behaves exactly like [`Self::from_mesh_gl`];
    /// non-manifold input is kept as a triangle soup (`status()` stays
    /// `NoError`) as long as it is geometrically closed and orientable,
    /// otherwise the result is empty with `Error::NotClosed`. Soup-backed
    /// manifolds support booleans via `BooleanEngine::Robust`/`Auto`,
    /// transforms, and mesh export; pairing-dependent operations return
    /// empty results with `Error::NotManifold`.
    pub fn from_mesh_gl_robust(mesh: &MeshGL) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::AllowSoup, false, None)
    }

    /// Double-precision variant of [`Self::from_mesh_gl_robust`].
    pub fn from_mesh_gl64_robust(mesh: &MeshGL64) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::AllowSoup, false, None)
    }

    /// Import a mesh of any supported precision and index width — e.g. an
    /// f64-vertex / u32-index `MeshGLP<f64, u32>` — without first converting
    /// its buffers to [`MeshGL`] or [`MeshGL64`].
    ///
    /// This is the generic body the C++ templates as
    /// `Impl::Impl(const MeshGLP<Precision, I>&)`; the C++ publicly exposes
    /// only its `MeshGL` and `MeshGL64` instantiations, which here are
    /// [`Self::from_mesh_gl`] (`P = f32, I = u32`) and [`Self::from_mesh_gl64`]
    /// (`P = f64, I = u64`) — calling this with those parameters gives
    /// identical results. Precision follows `P`: `f32` data is widened into
    /// the f64 kernel exactly as [`Self::from_mesh_gl`] does, `f64` data is
    /// consumed losslessly. Vertex and merge indices must fit the actual
    /// vertex table before conversion to signed kernel IDs. Face IDs and
    /// run original IDs are kept as in [`Self::from_mesh_gl`].
    pub fn from_mesh_glp<P: MeshPrecision, I: MeshIndex>(mesh: &MeshGLP<P, I>) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::Strict, false, None)
    }

    /// Generic variant of [`Self::from_mesh_gl_robust`] /
    /// [`Self::from_mesh_gl64_robust`]: non-manifold input that is closed and
    /// orientable is kept as a triangle soup for the robust boolean engine.
    /// Precision and index handling are as in [`Self::from_mesh_glp`].
    pub fn from_mesh_glp_robust<P: MeshPrecision, I: MeshIndex>(mesh: &MeshGLP<P, I>) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::AllowSoup, false, None)
    }

    /// [`Self::from_mesh_gl64_robust`] for meshes the robust boolean engine
    /// assembled itself (`robust::assemble`), which skip
    /// `edge_op::swap_degenerates`, unlike the C++ import: a boolean result
    /// legitimately contains coplanar antiparallel adjacencies, whose
    /// flood-filled face normals make the swap misclassify large valid
    /// triangles and physically move the surface (the full reasoning and
    /// evidence are at the simplification in `robust::assemble`).
    /// Every other import path — including user meshes coming in through
    /// [`Self::from_mesh_gl_robust`] — is unaffected.
    ///
    /// `refs`, when given, replaces the runs: one `TriRef` per triangle of
    /// `mesh` and the relations their mesh IDs name (robust/provenance.rs),
    /// kept verbatim — coplanar IDs included, as the fast engine keeps its
    /// inputs' — so simplification and export see each triangle's source face.
    pub(crate) fn from_mesh_gl64_robust_assembled(
        mesh: &MeshGL64,
        refs: Option<AssembledRefs>,
    ) -> Self {
        Self::from_mesh_impl(mesh, ImportMode::AllowSoup, true, refs)
    }

    fn from_mesh_impl<P: MeshPrecision, I: MeshIndex>(
        mesh: &MeshGLP<P, I>,
        mode: ImportMode,
        skip_swap: bool,
        refs: Option<AssembledRefs>,
    ) -> Self {
        use crate::types::Error;
        // Output change for malformed input only (manifold-sharp should mirror
        // these checks before narrowing). Previously a partial final row was
        // ignored and vertex 2^32 could alias vertex 0 after a C++-style cast.
        // The regression cases in validation.rs used to report NoError. No
        // expected values for complete meshes or provenance IDs change.
        // Run boundaries must likewise be whole, ordered triangle offsets:
        // an unchecked final offset could otherwise cause an unbounded scan.
        let (num_prop, num_vert, num_tri) = match import_indices::layout(
            mesh.num_prop.to_u64(),
            mesh.vert_properties.len(),
            mesh.tri_verts.len(),
        ) {
            Layout::Empty => return Self::make_empty(Error::NoError),
            Layout::MissingPositions => return Self::make_empty(Error::MissingPositionProperties),
            Layout::BadProperties => return Self::make_empty(Error::PropertiesWrongLength),
            Layout::BadTriangles => return Self::make_empty(Error::InvalidConstruction),
            Layout::TooLarge => return Self::make_empty(Error::ResultTooLarge),
            Layout::Ready(s, n, t) => (s, n, t),
        };
        if num_vert < 4 || num_tri < 4 {
            return Self::make_empty(match mode {
                ImportMode::Strict => crate::types::Error::NotManifold,
                ImportMode::AllowSoup => crate::types::Error::NotClosed,
            });
        }
        if mesh.merge_from_vert.len() != mesh.merge_to_vert.len() {
            return Self::make_empty(crate::types::Error::MergeVectorsDifferentLengths);
        }
        if !import_indices::transforms(mesh.run_transform.len(), mesh.run_original_id.len()) {
            return Self::make_empty(crate::types::Error::TransformWrongLength);
        }
        let run_count = mesh.run_original_id.len().max(1);
        if !mesh.run_index.is_empty()
            && ((mesh.run_index.len() != run_count && mesh.run_index.len() != run_count + 1)
                || !import_indices::ordered_runs(&mesh.run_index, mesh.tri_verts.len(), I::to_u64)
                || (mesh.run_index.len() > run_count
                    && mesh.run_index[run_count].to_u64() != mesh.tri_verts.len() as u64))
        {
            return Self::make_empty(Error::RunIndexWrongLength);
        }
        if !mesh.face_id.is_empty() && mesh.face_id.len() != num_tri {
            return Self::make_empty(crate::types::Error::FaceIdWrongLength);
        }
        if !mesh.vert_properties.iter().all(|x| x.to_f64().is_finite()) {
            return Self::make_empty(crate::types::Error::NonFiniteVertex);
        }
        if !mesh.run_transform.iter().all(|x| x.to_f64().is_finite()) {
            return Self::make_empty(crate::types::Error::InvalidConstruction);
        }
        // Output change: short tangent tables used to panic in sort_geometry.
        // Manifold-sharp should reject partial and extra rows the same way.
        if !crate::types::tangent_indices::valid(mesh.halfedge_tangent.len(), mesh.tri_verts.len())
        {
            return Self::make_empty(Error::InvalidTangents);
        }
        if !mesh.halfedge_tangent.iter().all(|x| x.to_f64().is_finite()) {
            return Self::make_empty(crate::types::Error::InvalidConstruction);
        }

        if !import_indices::bounded(&mesh.merge_from_vert, num_vert, I::to_u64)
            || !import_indices::bounded(&mesh.merge_to_vert, num_vert, I::to_u64)
        {
            return Self::make_empty(Error::MergeIndexOutOfBounds);
        }
        if !import_indices::bounded(&mesh.tri_verts, num_vert, I::to_u64) {
            return Self::make_empty(Error::VertexOutOfBounds);
        }

        let mut imp = ManifoldImpl::new();
        imp.num_prop = num_prop.saturating_sub(3);

        imp.vert_pos = (0..num_vert)
            .map(|i| {
                let p = mesh.get_vert_pos(i);
                Vec3::new(p[0].to_f64(), p[1].to_f64(), p[2].to_f64())
            })
            .collect();

        if imp.num_prop > 0 {
            imp.properties = (0..num_vert)
                .flat_map(|i| {
                    let offset = i * num_prop;
                    mesh.vert_properties[offset + 3..offset + num_prop]
                        .iter()
                        .map(|&v| v.to_f64())
                        .collect::<Vec<_>>()
                })
                .collect();
        }

        // Build prop2vert mapping from merge vectors
        let has_merges = !mesh.merge_from_vert.is_empty();
        let needs_prop_map = imp.num_prop > 0 && has_merges;
        let prop2vert: Vec<i32> = if has_merges {
            import_indices::merge_map(
                num_vert,
                &mesh.merge_from_vert,
                &mesh.merge_to_vert,
                I::to_u64,
            )
        } else {
            vec![]
        };

        // Set up mesh relations from runOriginalID (matches C++ MeshGL constructor)
        let run_index: Vec<usize> = if mesh.run_index.is_empty() {
            vec![0, 3 * num_tri]
        } else {
            let mut ri: Vec<usize> = mesh
                .run_index
                .iter()
                .map(|&v| v.to_u64() as usize)
                .collect();
            if ri.len() == run_count {
                ri.push(3 * num_tri);
            }
            ri
        };
        let mut run_original_id: Vec<u32> = mesh.run_original_id.clone();
        let num_runs = run_original_id.len().max(1);
        let start_id = crate::impl_mesh::reserve_ids(num_runs as u32) as i32;
        if run_original_id.is_empty() {
            run_original_id.push(start_id as u32);
        }

        // Build tri_ref for all input tris
        let mut all_tri_ref: Vec<crate::types::TriRef> =
            vec![crate::types::TriRef::default(); num_tri];
        for (i, &orig_id) in run_original_id.iter().enumerate() {
            let mesh_id = start_id + i as i32;
            let run_start = if i < run_index.len() {
                run_index[i] / 3
            } else {
                num_tri
            };
            let run_end = if i + 1 < run_index.len() {
                run_index[i + 1] / 3
            } else {
                num_tri
            };
            for tri in run_start..run_end {
                if tri < all_tri_ref.len() {
                    all_tri_ref[tri].mesh_id = mesh_id;
                    all_tri_ref[tri].original_id = orig_id as i32;
                    all_tri_ref[tri].face_id =
                        if !mesh.face_id.is_empty() && tri < mesh.face_id.len() {
                            mesh.face_id[tri].to_u64() as i32
                        } else {
                            -1
                        };
                    all_tri_ref[tri].coplanar_id = tri as i32;
                }
            }
            let transform = if mesh.run_transform.len() >= (i + 1) * 12 {
                let m = &mesh.run_transform[i * 12..i * 12 + 12];
                Mat3x4::from_cols(
                    Vec3::new(m[0].to_f64(), m[1].to_f64(), m[2].to_f64()),
                    Vec3::new(m[3].to_f64(), m[4].to_f64(), m[5].to_f64()),
                    Vec3::new(m[6].to_f64(), m[7].to_f64(), m[8].to_f64()),
                    Vec3::new(m[9].to_f64(), m[10].to_f64(), m[11].to_f64()),
                )
            } else {
                Mat3x4::identity()
            };
            // run_flags is a bitmask (#1718): bit 0 = backside, bit 1 = hasNormals.
            let flags = if i < mesh.run_flags.len() {
                mesh.run_flags[i]
            } else {
                0
            };
            let back_side = (flags & 1) != 0;
            // Defensively require >= 3 extra props so a caller setting the bit on a
            // too-small MeshGL doesn't make us read past the slot 0..2 bounds.
            let run_has_normals = (flags & 2) != 0 && imp.num_prop >= 3;
            imp.mesh_relation.mesh_id_transform.insert(
                mesh_id,
                crate::types::Relation {
                    original_id: orig_id as i32,
                    transform,
                    back_side,
                    has_normals: run_has_normals,
                },
            );
        }

        let keep_coplanar = refs.is_some();
        if let Some(refs) = refs {
            all_tri_ref = refs.tri_ref;
            imp.mesh_relation.mesh_id_transform = refs.relations;
        }

        // Build triangles, filtering out degenerates from merges
        let mut tri_prop: Vec<IVec3> = Vec::with_capacity(num_tri);
        let mut tri_vert: Vec<IVec3> = Vec::new();
        if needs_prop_map {
            tri_vert.reserve(num_tri);
        }
        imp.mesh_relation.tri_ref.clear();
        imp.mesh_relation.tri_ref.reserve(num_tri);

        if !mesh.halfedge_tangent.is_empty() {
            imp.halfedge_tangent.reserve(3 * num_tri);
        }

        for i in 0..num_tri {
            let t = mesh.get_tri_verts(i);
            // Bounds were checked at full width before these exact conversions.
            let tri_p = IVec3::new(
                t[0].to_u64() as i32,
                t[1].to_u64() as i32,
                t[2].to_u64() as i32,
            );

            // Keep the original property corners for seams, but skip a
            // triangle if any two of its position corners now coincide.
            if let Some((a, b, c)) = import_indices::triangle(&prop2vert, tri_p.x, tri_p.y, tri_p.z)
            {
                let tri_v = IVec3::new(a, b, c);
                if needs_prop_map {
                    tri_prop.push(tri_p);
                    tri_vert.push(tri_v);
                } else {
                    tri_prop.push(tri_v);
                }
                imp.mesh_relation.tri_ref.push(all_tri_ref[i]);
                // Manifold-sharp should keep these three rows with the
                // surviving face. A collapsed first triangle used to shift
                // its tangents onto the next face (tangent_provenance.rs).
                if !mesh.halfedge_tangent.is_empty() {
                    for c in 0..3 {
                        let [x, y, z, w] =
                            crate::types::tangent_indices::row(&mesh.halfedge_tangent, i, c);
                        imp.halfedge_tangent.push(crate::linalg::Vec4::new(
                            x.to_f64(),
                            y.to_f64(),
                            z.to_f64(),
                            w.to_f64(),
                        ));
                    }
                }
            }
        }

        imp.create_halfedges(&tri_prop, &tri_vert);

        if !imp.is_manifold() {
            match mode {
                ImportMode::Strict => {
                    return Self::make_empty(crate::types::Error::NotManifold);
                }
                ImportMode::AllowSoup => {
                    // Keep the geometry as a validated triangle soup: unpaired
                    // halfedges allowed, no pairing-dependent pipeline steps.
                    return match crate::robust::soup::soupify(&mut imp, &tri_prop, &tri_vert) {
                        Ok(()) => {
                            imp.mesh_relation.original_id = -1;
                            imp.calculate_bbox();
                            // Single-precision soup gets the same f32
                            // tolerance floor as the manifold path below.
                            // Output change (manifold-sharp must mirror it):
                            // an f32 soup used to report a `get_tolerance()`
                            // of about 1e-12 * scale and now reports
                            // 1.19e-7 * scale, and Booleans carry that
                            // tolerance forward, so a later fast-engine
                            // Boolean collapses edges at that size.
                            imp.set_epsilon(mesh.tolerance.to_f64(), P::IS_SINGLE);
                            Self { imp }
                        }
                        Err(e) => Self::make_empty(e),
                    };
                }
            }
        }

        // A Manifold created from input mesh is never an original
        imp.mesh_relation.original_id = -1;

        // C++ pipeline: DedupePropVerts, SetNormalsAndCoplanar,
        // RemoveDegenerates, RemoveUnreferencedVerts, SortGeometry
        // Note: CleanupTopology omitted — it would fix opposite-face meshes but
        // conflicts with is_manifold check ordering.
        imp.dedupe_prop_verts();
        imp.calculate_bbox();
        // The mesh's tolerance raises epsilon and tolerance alike, and a
        // single-precision mesh's tolerance is floored at an f32 step of its
        // scale: its positions are only that exact, so differences below it
        // are rounding, not shape.
        //
        // Output change (manifold-sharp must mirror it in its `MeshGL`
        // import): the f32 floor is new. Without it a Boolean on f32 input
        // treated the input as exact to 1e-12 of its scale and kept edges far
        // shorter than an f32 step, needles whose corners coincide when the
        // result is exported as a `MeshGL`. Evidence:
        // `edge_op::tests::test_single_precision_import_tolerance_is_an_f32_step`
        // and `test_union_leaves_no_edge_shorter_than_tolerance` (MatterCAD's
        // thread-and-core union exported two such triangles; now none).
        // Expected values that moved: Thingi10K #1147177, imported as single
        // precision, reads 3202 verts, 6420 tris, genus 5 instead of 3206,
        // 6424, genus 4 (`thingi_1147177_import_counts`). A `MeshGL64` import
        // is unchanged.
        imp.set_epsilon(mesh.tolerance.to_f64(), P::IS_SINGLE);
        // Supplied references keep their own coplanar groups (the flood fill
        // still sets the face normals).
        let kept: Vec<i32> = if keep_coplanar {
            imp.mesh_relation
                .tri_ref
                .iter()
                .map(|r| r.coplanar_id)
                .collect()
        } else {
            Vec::new()
        };
        imp.set_normals_and_coplanar();
        for (r, &c) in imp.mesh_relation.tri_ref.iter_mut().zip(&kept) {
            r.coplanar_id = c;
        }
        if skip_swap {
            // remove_degenerates without its swap_degenerates stage; see
            // `Self::from_mesh_gl64_robust_assembled`.
            crate::edge_op::cleanup_topology(&mut imp);
            crate::edge_op::collapse_short_edges(&mut imp, 0);
            crate::face_op::calculate_vert_normals(&mut imp);
        } else {
            crate::edge_op::remove_degenerates(&mut imp, 0);
        }
        imp.remove_unreferenced_verts();
        imp.sort_geometry();
        Self { imp }
    }

    pub fn get_mesh_gl(&self, normal_idx: i32) -> MeshGL {
        self.get_mesh_gl_impl(normal_idx)
    }

    /// Export a double-precision mesh straight from the f64 kernel. Unlike
    /// [`Self::get_mesh_gl`], nothing narrows on this path — coordinates,
    /// tangents, transforms, and tolerance come out at full f64 precision — and
    /// the tolerance is *not* floored at `f32::EPSILON * bbox.scale()`, matching
    /// C++ `GetMeshGL64` vs `GetMeshGL`.
    pub fn get_mesh_gl64(&self, normal_idx: i32) -> MeshGL64 {
        self.get_mesh_gl_impl(normal_idx)
    }

    /// Export a mesh of any supported precision and index width, e.g.
    /// `get_mesh_glp::<f64, u32>(-1)` for f64 vertices with u32 indices.
    ///
    /// This is the generic body the C++ templates as
    /// `GetMeshGLImpl<Precision, I>`; the C++ publicly exposes only its
    /// `GetMeshGL` and `GetMeshGL64` instantiations, which here are
    /// [`Self::get_mesh_gl`] (`P = f32, I = u32`) and [`Self::get_mesh_gl64`]
    /// (`P = f64, I = u64`). Precision follows `P`: `f32` narrows every value
    /// and floors the exported tolerance at `f32::EPSILON * bbox.scale()`
    /// like [`Self::get_mesh_gl`]; `f64` is lossless and leaves the tolerance
    /// unfloored like [`Self::get_mesh_gl64`]. The kernel indexes with 32
    /// bits; `I` only sets the width of the exported index buffers.
    pub fn get_mesh_glp<P: MeshPrecision, I: MeshIndex>(&self, normal_idx: i32) -> MeshGLP<P, I> {
        self.get_mesh_gl_impl(normal_idx)
    }

    /// Write the manifold to a Wavefront OBJ-format string.
    /// Mirrors C++ `Manifold::WriteOBJ`, using 19-digit fixed precision and
    /// sorting faces for deterministic output. Also emits `# tolerance` and
    /// `# epsilon` comment metadata.
    pub fn write_obj(&self) -> String {
        let mesh = self.get_mesh_gl64(-1);
        let epsilon = self.imp.epsilon;
        let mut out = String::new();
        out.push_str("# ======= begin mesh ======\n");
        out.push_str(&format!("# tolerance = {:.19}\n", mesh.tolerance));
        out.push_str(&format!("# epsilon = {:.19}\n", epsilon));
        let num_prop = mesh.num_prop as usize;
        for i in 0..mesh.num_vert() {
            let offset = i * num_prop;
            out.push_str(&format!(
                "v {:.19} {:.19} {:.19}\n",
                mesh.vert_properties[offset],
                mesh.vert_properties[offset + 1],
                mesh.vert_properties[offset + 2]
            ));
        }
        let mut tris: Vec<[u64; 3]> = (0..mesh.num_tri())
            .map(|i| {
                [
                    mesh.tri_verts[3 * i] + 1,
                    mesh.tri_verts[3 * i + 1] + 1,
                    mesh.tri_verts[3 * i + 2] + 1,
                ]
            })
            .collect();
        tris.sort();
        for t in &tris {
            out.push_str(&format!("f {} {} {}\n", t[0], t[1], t[2]));
        }
        out.push_str("# ======== end mesh =======\n");
        out
    }

    /// Read a manifold from a Wavefront OBJ-format string. Recognizes the
    /// `# tolerance` and `# epsilon` comment metadata emitted by `write_obj`.
    pub fn read_obj(source: &str) -> Self {
        let mut mesh = MeshGL64 {
            num_prop: 3,
            ..Default::default()
        };
        let mut epsilon: Option<f64> = None;
        for line in source.lines() {
            let trimmed = line.trim_end_matches(['\r', '\n']);
            if let Some(rest) = trimmed.strip_prefix("# tolerance = ") {
                if let Ok(v) = rest.trim().parse::<f64>() {
                    mesh.tolerance = v;
                }
            } else if let Some(rest) = trimmed.strip_prefix("# epsilon = ") {
                if let Ok(v) = rest.trim().parse::<f64>() {
                    epsilon = Some(v);
                }
            } else if let Some(rest) = trimmed.strip_prefix("v ") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if parts.len() >= 3 {
                    if let (Ok(x), Ok(y), Ok(z)) = (
                        parts[0].parse::<f64>(),
                        parts[1].parse::<f64>(),
                        parts[2].parse::<f64>(),
                    ) {
                        mesh.vert_properties.push(x);
                        mesh.vert_properties.push(y);
                        mesh.vert_properties.push(z);
                    }
                }
            } else if let Some(rest) = trimmed.strip_prefix("f ") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if parts.len() >= 3 {
                    let parse_vert = |s: &str| -> Option<u64> {
                        // OBJ face entries may be "v", "v/vt", or "v/vt/vn"
                        let first = s.split('/').next()?;
                        first.parse::<u64>().ok().map(|n| n - 1)
                    };
                    if let (Some(a), Some(b), Some(c)) = (
                        parse_vert(parts[0]),
                        parse_vert(parts[1]),
                        parse_vert(parts[2]),
                    ) {
                        mesh.tri_verts.push(a);
                        mesh.tri_verts.push(b);
                        mesh.tri_verts.push(c);
                    }
                }
            }
        }
        let mut m = Self::from_mesh_gl64(&mesh);
        if let Some(e) = epsilon {
            m.apply_epsilon(e);
        }
        m
    }

    fn apply_epsilon(&mut self, epsilon: f64) {
        self.imp.set_epsilon(epsilon, false);
    }
} // impl Manifold
