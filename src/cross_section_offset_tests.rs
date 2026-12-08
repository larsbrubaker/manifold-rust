// Copyright 2026 Lars Brubaker
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// cross_section_offset_tests.rs — tests of CrossSection::offset and
// offset_with_params (cross_section_ops.rs): join-type and segment defaults,
// the zero-delta early return, and which sections count as having no region
// (clockwise-only contours offset to nothing, segments grow into bars), with
// sweeps over placements that show the rule does not depend on where a
// section sits.

use super::*;

/// C++ `Offset` defaults to Round joins with `circularSegments = 0`, which
/// derives the arc tolerance from `Quality::GetCircularSegments(delta)`.
#[test]
fn test_cross_section_offset_default_segments_match_quality() {
    let sq = CrossSection::square(1.0);
    let n = crate::types::Quality::get_circular_segments(3.0);
    let expected = sq.offset_with_params(3.0, 1, 2.0, n).to_polygons();
    assert_eq!(sq.offset(3.0).to_polygons(), expected);
    assert_eq!(
        sq.offset_with_params(3.0, 1, 2.0, 0).to_polygons(),
        expected
    );
}

/// An offset by zero (either sign) gives the section back bit for bit,
/// with every join type: no start vertex moves, no coordinate snaps to the
/// offsetter's decimal grid, and a pending transform is applied as usual.
/// Every offset runs on a clone of a section whose transform is still
/// pending (cloning keeps it pending; reading a clone bakes only that clone).
#[test]
fn test_cross_section_offset_by_zero_is_unchanged() {
    let bits = |p: &Polygons| -> Vec<Vec<(u64, u64)>> {
        p.iter()
            .map(|c| c.iter().map(|v| (v.x.to_bits(), v.y.to_bits())).collect())
            .collect()
    };
    let ring = CrossSection::square(10.0)
        .difference(&CrossSection::square(4.0).translate(Vec2::new(3.0, 3.0)))
        .translate(Vec2::new(1.5, -2.0));
    let circle = CrossSection::circle(3.0, 32).translate(Vec2::new(0.1, 0.2));
    let mirrored = CrossSection::circle(3.0, 32)
        .mirror(Vec2::new(1.0, 0.0))
        .rotate(30.0);
    for pending in [ring, circle, mirrored] {
        assert!(pending.lock().transform != IDENTITY);
        let want = bits(&pending.clone().to_polygons());
        for delta in [0.0, -0.0] {
            assert_eq!(bits(&pending.clone().offset(delta).to_polygons()), want);
            for join_type in 0..4 {
                let cs = pending.clone();
                assert_eq!(
                    bits(
                        &cs.offset_with_params(delta, join_type, 2.0, 0)
                            .to_polygons()
                    ),
                    want
                );
            }
        }
        assert!(pending.lock().transform != IDENTITY);
    }
}

/// A clockwise-only section is the empty set under the Positive fill rule,
/// so it offsets to an empty section whatever the delta: nothing grows into
/// nothing. The public way to build one is a Rect inverted on one axis (one
/// clockwise contour, area -4; mirrored back it stays clockwise).
#[test]
fn test_cross_section_offset_of_clockwise_only_is_empty() {
    let inverted = || {
        CrossSection::from_rect(&Rect {
            min: Vec2::new(2.0, 0.0),
            max: Vec2::new(0.0, 2.0),
        })
    };
    for cs in &[inverted(), inverted().mirror(Vec2::new(1.0, 0.0))] {
        assert!(!cs.is_empty());
        assert_eq!(cs.area(), -4.0);
        for delta in [1.0, -0.5, 0.0] {
            assert!(cs.offset(delta).is_empty());
            for join_type in 0..4 {
                assert!(cs.offset_with_params(delta, join_type, 2.0, 0).is_empty());
            }
        }
    }
    // A Rect inverted on both axes is a half-turn of a real square: it keeps
    // its region and offsets like the square.
    let half_turn = CrossSection::from_rect(&Rect {
        min: Vec2::new(2.0, 2.0),
        max: Vec2::new(0.0, 0.0),
    });
    assert_eq!(half_turn.offset_with_params(1.0, 2, 2.0, 0).area(), 16.0);
}

/// A zero-area contour is still a set of points (a segment), so a positive
/// offset grows it into a bar, as 0.19.6 and C++ Manifold do; a negative
/// offset leaves nothing (new with clipper2-rust 2.0: 0.19.6 gave a region
/// there, 5.5 round / 6 miter for the 5x0 square by -0.5); a zero offset
/// returns it unchanged. Areas pinned for Round (1) and Miter (2) joins.
#[test]
fn test_cross_section_offset_of_zero_area_contour() {
    let cases = [
        // (section, area by +1 round, area by +1 miter)
        (
            CrossSection::square_vec2(Vec2::new(5.0, 0.0), false),
            12.82842712,
            14.0,
        ),
        (
            CrossSection::hull_points(&[
                Vec2::new(0.0, 0.0),
                Vec2::new(1.0, 1.0),
                Vec2::new(2.0, 2.0),
            ]),
            8.485281360000002,
            9.656854226575746,
        ),
        (
            CrossSection::square(2.0).scale(Vec2::new(1.0, 0.0)),
            6.828427120000001,
            8.0,
        ),
    ];
    for (cs, round, miter) in &cases {
        assert!(!cs.is_empty());
        assert_eq!(cs.area(), 0.0);
        assert_eq!(cs.offset_with_params(1.0, 1, 2.0, 0).area(), *round);
        assert_eq!(cs.offset_with_params(1.0, 2, 2.0, 0).area(), *miter);
        assert_eq!(cs.offset(1.0).area(), *round);
        for join_type in 0..4 {
            assert!(cs.offset_with_params(-0.5, join_type, 2.0, 0).is_empty());
            assert_eq!(
                cs.offset_with_params(0.0, join_type, 2.0, 0).to_polygons(),
                cs.to_polygons()
            );
        }
    }
}

/// The sliver hull of three nearly collinear points: its computed area is
/// f64 noise whose sign depends on where it sits.
fn sliver_hull() -> CrossSection {
    CrossSection::hull_points(&[
        Vec2::new(0.1, 0.3),
        Vec2::new(0.7, 0.9),
        Vec2::new(1.3, 1.5),
    ])
}

/// How far a placed section's offset area may stray from the unplaced
/// one's: the offsetter snaps every output vertex to the 10^-8 grid, which
/// moves an area of about this size by at most about perimeter * 10^-8.
const PLACED_AREA_TOLERANCE: f64 = 1e-6;

/// Fixed rotations (degrees) and translations for the placement sweeps:
/// 24 x 12 = 288 placements, deterministic.
fn placements() -> Vec<(f64, Vec2)> {
    let translations = [
        (0.0, 0.0),
        (100.0, 100.0),
        (10.0, 10.0),
        (-37.25, 12.5),
        (1234.5, -987.25),
        (0.3, -0.7),
        (-5000.0, 5000.0),
        (77.7, 3.3),
        (-0.001, 0.002),
        (250.125, 250.125),
        (-999.9, -0.1),
        (31.4159, -27.1828),
    ];
    let mut out = Vec::new();
    for k in 0..24 {
        let degrees = k as f64 * 15.7 + 1.0;
        for &(x, y) in &translations {
            out.push((degrees, Vec2::new(x, y)));
        }
    }
    out
}

/// A segment grows into the same bar wherever it sits. The reviewer's two
/// repros (translated by (100, 100): computed area -2.1e-14; rotated 1
/// degree and translated by (10, 10): -8.9e-16) and a sweep of 288
/// placements all give the unplaced hull's bar under a +1 offset.
#[test]
fn test_cross_section_offset_of_sliver_hull_grows_wherever_it_sits() {
    let bar = sliver_hull().offset(1.0).area();
    assert!((bar - 6.2225).abs() < 1e-3, "{bar}");
    let repros = [
        sliver_hull().translate(Vec2::new(100.0, 100.0)),
        sliver_hull().rotate(1.0).translate(Vec2::new(10.0, 10.0)),
    ];
    for cs in &repros {
        assert!(cs.area() < 0.0);
        assert!((cs.offset(1.0).area() - bar).abs() <= PLACED_AREA_TOLERANCE);
    }
    for (degrees, t) in placements() {
        let placed = sliver_hull().rotate(degrees).translate(t);
        let area = placed.offset(1.0).area();
        assert!(
            (area - bar).abs() <= PLACED_AREA_TOLERANCE,
            "rotate {degrees} translate {t:?}: {area} vs {bar}"
        );
        assert!(placed.offset(-0.5).is_empty());
    }
}

/// Rectangles 3 long and 1e-14 to 2.8e-14 thin, rotated and translated by a
/// fixed sequence of 2000 placements (both a corner-anchored and a centred
/// `square_vec2`, 4000 sections), are segments too: each grows into its
/// unplaced bar under +1. Before the grid margin, 45 of them computed a
/// negative area and offset to nothing.
#[test]
fn test_cross_section_offset_of_thin_rectangles_grows_wherever_they_sit() {
    for k in 0..2000 {
        let degrees = k as f64 * 0.7919 + 0.37;
        let t = Vec2::new(
            (k % 17) as f64 * 61.3 - 500.0,
            (k % 13) as f64 * -47.9 + 300.0,
        );
        let w = 1e-14 * (1.0 + (k % 7) as f64 * 0.3);
        for thin in [
            CrossSection::square_vec2(Vec2::new(w, 3.0), false),
            CrossSection::square_vec2(Vec2::new(3.0, w), true),
        ] {
            let bar = thin.offset(1.0).area();
            assert!(bar > 6.0);
            let area = thin.rotate(degrees).translate(t).offset(1.0).area();
            assert!(
                (area - bar).abs() <= PLACED_AREA_TOLERANCE,
                "width {w} rotate {degrees} translate {t:?}: {area} vs {bar}"
            );
        }
    }
}

/// A Rect inverted on one axis stays clockwise-only, so offsets to nothing,
/// wherever it is moved or turned.
#[test]
fn test_cross_section_offset_of_placed_clockwise_rect_is_empty() {
    let inverted = CrossSection::from_rect(&Rect {
        min: Vec2::new(2.0, 0.0),
        max: Vec2::new(0.0, 2.0),
    });
    let sections = [
        inverted.translate(Vec2::new(100.0, 100.0)),
        inverted.rotate(37.0),
        inverted.rotate(1.0).translate(Vec2::new(10.0, 10.0)),
        inverted
            .mirror(Vec2::new(1.0, 0.0))
            .translate(Vec2::new(100.0, 100.0)),
        inverted.mirror(Vec2::new(0.0, 1.0)).rotate(200.0),
    ];
    for cs in &sections {
        assert!(cs.area() < -3.9);
        for delta in [1.0, -0.5, 0.0] {
            assert!(cs.offset(delta).is_empty());
            for join_type in 0..4 {
                assert!(cs.offset_with_params(delta, join_type, 2.0, 0).is_empty());
            }
        }
    }
}

/// A Rect inverted on one axis and 1e-10 thick, far within a few grid units
/// of flat (`w * h <= 2 * (w + h) * g`, g = 1e-8), is clockwise by less than
/// the grid can tell: it is a segment, so +1 grows it into the same bar as
/// a zero-height rectangle, -0.5 leaves nothing and 0 returns it unchanged.
#[test]
fn test_cross_section_offset_of_inverted_rect_thinner_than_grid_is_a_segment() {
    let thin = CrossSection::from_rect(&Rect {
        min: Vec2::new(2.0, 0.0),
        max: Vec2::new(0.0, 1e-10),
    });
    assert!(thin.area() < 0.0);
    let segment = CrossSection::square_vec2(Vec2::new(2.0, 0.0), false);
    for join_type in [1, 2] {
        let want = segment.offset_with_params(1.0, join_type, 2.0, 0).area();
        let got = thin.offset_with_params(1.0, join_type, 2.0, 0).area();
        assert!(
            (got - want).abs() <= PLACED_AREA_TOLERANCE,
            "{got} vs {want}"
        );
        assert!(thin.offset_with_params(-0.5, join_type, 2.0, 0).is_empty());
        assert_eq!(
            thin.offset_with_params(0.0, join_type, 2.0, 0)
                .to_polygons(),
            thin.to_polygons()
        );
    }
}
