# manifold-rust

[![crates.io](https://img.shields.io/crates/v/manifold-rust.svg)](https://crates.io/crates/manifold-rust)
[![docs.rs](https://docs.rs/manifold-rust/badge.svg)](https://docs.rs/manifold-rust)
[![NuGet](https://img.shields.io/nuget/v/ManifoldRust.svg)](https://www.nuget.org/packages/ManifoldRust)
[![license](https://img.shields.io/crates/l/manifold-rust.svg)](https://github.com/larsbrubaker/manifold-rust/blob/main/LICENSE)

**3D mesh booleans in pure Rust — exact on clean geometry, robust on real-world geometry.**

[![Live WASM demo](README_HERO.png)](https://larsbrubaker.github.io/manifold-rust/)

<p align="center"><a href="https://larsbrubaker.github.io/manifold-rust/"><b>▶ Try the live demo</b></a></p>

## What this is

Two things in one library:

1. **A pure-Rust port of [Manifold](https://github.com/elalish/manifold)** (Emmett Lalish's
   C++ geometry kernel, v3.5.4) — union / intersection / difference on triangle meshes,
   plus constructors, cross-sections, convex hull, Minkowski, SDF meshing and smooth
   subdivision. The port follows the C++ algorithms and passes every ported C++ test,
   with exact expected values pinned so no output changes by accident. Where it does
   better than the C++ on purpose, the code says how and why.

2. **A second, original "robust" boolean engine** that the C++ library does not have. It
   accepts the meshes real pipelines actually contain — triangle soup, scans, Thingiverse
   downloads: non-manifold connectivity, self-intersections, doubled sheets, disconnected
   shells, internal voids, inside-out bodies. It computes on exact rational arithmetic with
   a mesh-arrangement formulation (Zhou, Grinspun, Zorin & Jacobson 2016), so its answers
   are decided by exact predicates rather than by tolerances.

## Why you'd use it

- **The exact engine is the C++ reference's algorithm**, down to the tie-breaking order of
  the symbolic-perturbation predicates — so results agree with the implementation the rest
  of the ecosystem uses, with no FFI and clean WASM builds. The few places its output
  differs are listed in [PORTING_PLAN.md](PORTING_PLAN.md).
- **The robust engine handles what the exact engine can't.** It has been swept over the
  whole [Thingi10K](https://ten-thousand-models.appspot.com/) corpus (~10k meshes):
  **0 `NotClosed` failures**, and every volume disagreement above the sampling-noise floor
  was arbitrated by an independent Monte-Carlo referee — **in the robust engine's favour in
  every case** (~150 arbitrated meshes). The typical exact-engine failure on such input is
  2–3× volume overcounting on self-overlapping shells.
- **`Auto` gives you clean data by default.** It picks the fast exact engine only when that
  is provably safe (both operands manifold *and* free of self-intersections, a cached
  ~0.2 ms exact scan), and the robust engine otherwise. You do not have to know which kind
  of mesh you were handed.

## Features

- Booleans: union, intersection, difference (also `+` `-` `^` operators), n-ary batch and
  CSG-tree evaluation
- Constructors and modeling: cube / sphere / cylinder, extrude, revolve, convex hull,
  Minkowski sum & difference, SDF level sets, smooth subdivision, 2D cross-sections
- Mesh repair utilities: `repair_orientation()` for inside-out bodies,
  `rebuild_solid(rule)` to re-derive a solid from the winding numbers when rewinding is
  not enough, `has_self_intersections()` as an exact self-scan
- Cooperative **cancellation** and coarse **progress reporting** through the whole boolean
  pipeline (library → C FFI → WASM → demo)
- Optional `parallel` feature (rayon) — results stay **bit-identical** to the sequential
  build; only determinism-preserving sites are parallelized
- **C FFI** (`ffi/manifold_rs.h`) and **C#/.NET bindings** ([`dotnet/`](dotnet/README.md),
  [ManifoldRust on NuGet](https://www.nuget.org/packages/ManifoldRust))
- **WASM**: an interactive demo runs the whole engine in the browser —
  <https://larsbrubaker.github.io/manifold-rust/>

## Quickstart — Rust

```bash
cargo add manifold-rust
```

```rust
use manifold_rust::linalg::Vec3;
use manifold_rust::manifold::Manifold;
use manifold_rust::types::Error;

let cube = Manifold::cube(Vec3::new(1.0, 1.0, 1.0), true);
let sphere = Manifold::sphere(0.6, 32);

let result = cube.difference(&sphere);
assert_eq!(result.status(), Error::NoError);

println!("volume = {}", result.volume());
println!("area   = {}", result.surface_area());

let mesh = result.get_mesh_gl(0); // vert_properties / tri_verts, ready for a GPU
```

Messy input — import as soup and let `Auto` choose the engine:

```rust
use manifold_rust::types::{BooleanConfig, BooleanEngine};

// Imports geometry the strict pipeline would reject as NotManifold.
let scan = Manifold::from_mesh_gl_robust(&mesh);

// Per call…
let cut = scan.difference_with_engine(&cutter, BooleanEngine::Auto);

// …or once, process-wide.
BooleanConfig::set_default_engine(BooleanEngine::Auto);
let cut = scan.difference(&cutter);
```

Geometry that is not even closed imports as empty with `Error::NotClosed`. The default
engine remains `Exact`, so existing code is unchanged.

Parallel execution (bit-identical results, roughly 2× on heavy boolean workloads):

```toml
[dependencies]
manifold-rust = { version = "0.19", features = ["parallel"] }
```

## Quickstart — C# / .NET

```bash
dotnet add package ManifoldRust
```

```csharp
using ManifoldRust;

using Manifold body = Manifold.FromMesh(vertProperties, triVerts);
using Manifold hole = Manifold.FromMesh(holeVerts, holeTris);

// Check Status on every operand: a failed import is absorbed as empty geometry.
if (body.Status != ManifoldStatus.NoError || hole.Status != ManifoldStatus.NoError)
    throw new InvalidOperationException("bad input mesh");

Manifold.DefaultBooleanEngine = BooleanEngine.Auto;   // robust when it matters

using Manifold result = Manifold.BatchBoolean(new[] { body, hole }, ManifoldOpType.Subtract);
MeshGL mesh = result.GetMeshGL();
```

There is a double-precision path (`FromMesh64` / `GetMeshGL64`), a robust import
(`FromMeshRobust`), and `CancellationToken` support. Full binding documentation:
[`dotnet/README.md`](dotnet/README.md); the ABI itself is described in
[`ffi/manifold_rs.h`](ffi/manifold_rs.h).

### manifold-sharp — the same library, in C#

The `ManifoldRust` package above is a P/Invoke binding: it loads this Rust cdylib and calls
into it. [manifold-sharp](https://github.com/larsbrubaker/manifold-sharp) is the other
thing you might want — a complete pure C# **port** of manifold-rust, with no native library
at all, so it runs anywhere .NET runs, browser-wasm included. It is bit-exact with this
crate on identical inputs, and it lives as a submodule of
[agg-sharp](https://github.com/MatterHackers/agg-sharp).

The two projects check each other: manifold-sharp's oracle test lane runs the same
operations through its port *and* through this library via the binding, then compares the
exported meshes row for row with no slack.

## State of the project

- **Port: complete.** All 18 phases of the C++ engine (v3.5.4) are implemented and every
  C++ test is ported or covered, and the suite passes. The `#[ignore]`d tests are slow
  ones that pass in release, measurement fixtures run on demand, and an open bug pinned
  until its fix lands. Open work is in [PORTING_PLAN.md](PORTING_PLAN.md).
- **Performance: at parity with the sequential C++ build.** Sphere-minus-sphere at 2 M
  input triangles: 2.61 s (C++) vs 2.57 s (Rust); a 7 999-sphere grid union: 13.5 s vs
  14.5 s — identical triangle counts throughout, peak memory within ~10%. The `parallel`
  feature roughly doubles throughput. Reproduce with
  `cargo run --release --example perf_test` and `--example large_scene_test`.
- **Robust engine: corpus-validated** on Thingi10K. `src/robust/mod.rs`'s header says how
  it is verified; `examples/thingi_sweep.rs` and `examples/volume_referee.rs` are the
  sweep and the referee, and its open items are in [PORTING_PLAN.md](PORTING_PLAN.md).
- **Deliberate divergences from C++** are noted in a comment at the code that differs,
  saying what differs, why, which expected values it moved and what the C# twin
  (manifold-sharp, which verifies against this tree bit-for-bit) must mirror. They come in
  two kinds: accuracy fixes we stand behind, and inherited output shapes we would resolve
  toward the C++ but cannot change unilaterally without breaking that twin; the second
  kind says what a coordinated fix would take.

Known limits, honestly:

- Very large, heavily self-intersecting meshes can be **slow** in the robust engine —
  a handful of the ~10k corpus meshes exceed a 120 s budget and are reported as
  `Cancelled` rather than wrong. Speeding up the exact-predicate fallback is the top
  open item.
- The **WASM build is single-threaded**; the `parallel` feature is native-only.
- The robust engine requires input to be **closed**; anything else imports empty with
  `Error::NotClosed`.

## Building

```bash
cargo build
cargo test --release
```

Run the upstream C++ tests next to the matching Rust tests (needs the submodule):

```bash
git submodule update --init --recursive
```
```powershell
./validate-reference.ps1            # or: ./validate-reference.ps1 -Phase phase8
```

The WASM demo:

```bash
cd demo && bun run build:wasm && bun run dev
```

### Formal verification

On Linux or macOS with rustup, run the same check as CI.

```bash
bash verification/check.sh --install-toolchain  # first run
bash verification/check.sh                      # subsequent runs
```

The script downloads a pinned Verus release, checks its SHA-256 digest and runs
with `--no-cheating`. Normal Cargo builds need no verifier. The standalone
[proof root](verification/verify.rs) loads the [half-edge](src/halfedge.rs),
[orbit](src/orbit.rs) and [strict topology](src/strict.rs) modules directly.
Keep executable code shared and gate only specifications and proofs.

* For every half-edge slice, the check used by `ManifoldImpl::is_manifold` agrees
  with the connectivity predicate and accesses only valid indices. Live triangles
  close through three distinct position indices within the vertex buffer. Every
  directed edge has a reversed, reciprocal partner. Whole removed triangles and
  the empty mesh are allowed. Property indices are separate from positions.
* Next and previous stay in the same complete triangle for indices from zero
  through 2,147,483,645. This is the largest whole-triangle prefix of nonnegative
  i32 indices. Given in-bounds indices representable as i32, `pair_up` writes
  precisely the two reciprocal links. Callers must satisfy those preconditions
  and handle any displaced partners.
* Given a live start on a validated mesh, `for_vert` follows the outgoing fan
  at that vertex and returns to the start without repeating another edge.
  The walk takes at most one step per half-edge in the buffer, assuming the
  callback accepts each index and returns normally. Its visited set exists
  only in the proof. Invalid starts or broken steps stop traversal.
* The decision used by `is_2_manifold` is equivalent to the connectivity
  predicate plus two conditions on the original half-edges. No directed
  edge occurs twice, and starting at any live edge reaches every outgoing
  edge at its vertex. The proof covers filtering, sorting, group boundaries
  and sizes, adjacent duplicate detection and the choice of one walk per
  vertex. Unused positions and separate shells are allowed.
* [MeshGL import](src/import_indices.rs) checks complete property and triangle
  records, signed index capacity, transform counts, aligned run offsets and
  full-width bounds for both vertex IDs and merge pairs. Direct remapping
  preserves assignment order and drops triangles collapsed by a merge.
  The generic proofs assume a deterministic widening conversion. The proof
  root checks the u32 and u64 cases. Oversized MeshGL64 vertex and merge
  indices now report the corresponding bounds error instead of aliasing a
  different vertex through truncation.
* [Tangent indexing](src/tangent_indices.rs) checks the optional four-value
  row per half-edge and the three vectors per face. When a merge or soup
  cleanup drops a triangle, its tangents leave with it. When export groups
  faces into runs, each face takes its tangents along. Tests check those
  callers, including multi-run export and reflection.
* [Reflection](src/mirror.rs) reverses directed half-edges, remaps partners,
  and keeps property IDs at the corresponding corners. On complete triangles
  with representable indices and in-range nonnegative partners, reflection
  preserves the result of the connectivity check. Two reversals restore
  every half-edge field. The tangent lookup requires a paired edge.
* [Geometry sorting](src/reindex.rs) inverts unique, in-range selections
  and remaps endpoints and partners. Connectivity survives a face gather
  closed under pairing and a vertex reorder retaining every used vertex.
  Property compaction assigns increasing ranks to retained rows. Tests
  cover the parallel mapping callers, Morton ordering and attribute copies.

The [triangle section code](src/robust/section.rs) classifies plane contacts,
selects the intersection of two closed intervals given an exact ordering,
and distinguishes strict crossings from boundary vertices during coplanar
clipping. These proofs assume the signs and comparisons supplied by the
geometric predicates. They do not verify the multiprecision backend.

The [shadow kernels](src/bracket.rs) select a first finite sample and
an opposing sample before interpolation. The [vertex layout](src/output_ranges.rs)
checks each signed multiplicity and proves contiguous ranges, with an
explicit overflow result if the total exceeds signed 32-bit indexing.
After simplification and sorting, newly assembled exact results pass
through the strict classifier.

For robust Booleans, the [cell boundary](src/region.rs) uses either
positive or nonzero winding. Each wall separates material from empty
space exactly when it contributes a face. The normal points out of the
material. Around any complete cyclic sequence of labelled cells, the
signed face contributions cancel. This assumes correct windings and
incidence data. It does not establish the geometry of the arrangement,
the accuracy of floating-point interpolation, or one fan per vertex in
non-manifold soup output.

The checks rely on Verus, its solver and standard library models, including
the ordering and permutation guarantees of Rust's `sort_unstable` for tuple
keys. The topology checks start at the half-edge slice and position count
supplied by the mesh methods. The proofs assume successful allocation.
They do not cover floating-point attributes, geometric validity or the
correctness of Boolean operations.

## Support the project

manifold-rust is open source, free to use, and maintained in spare time as a labor of love
(friends James Smith and Dan Ruskin help out from time to time).
[MatterHackers](https://www.matterhackers.com) sponsors the work — it uses mesh booleans
extensively in production 3D-printing workflows, which is why a dependable pure-Rust
kernel exists at all.

- **Star the repo** — costs nothing, helps others find it
- **Report issues:** [open an issue](https://github.com/larsbrubaker/manifold-rust/issues);
  the demo's *Copy Debug Info* button captures everything a boolean bug report needs
- **Contribute:** PRs welcome — open an issue first for larger changes

> Part of the [rust-apps](https://github.com/larsbrubaker/rust-apps) suite — Rust graphics
> and geometry libraries by Lars Brubaker.

## License and credits

Apache-2.0, matching the original Manifold library.

- **[Emmett Lalish](https://github.com/elalish)** — author of the original
  [Manifold](https://github.com/elalish/manifold) C++ library, which this port follows.
- **[Lars Brubaker](https://github.com/larsbrubaker)** — port author, robust engine.
- **[MatterHackers](https://www.matterhackers.com)** — sponsor.
</content>
</invoke>
