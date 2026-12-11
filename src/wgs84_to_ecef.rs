use geo::{Point, Polygon};
use rstar::AABB;

const WGS84_A: f64 = 6_378_137.0;
const WGS84_F: f64 = 1.0 / 298.257_223_563;
const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);
const EPSILON: f64 = 10e-3;

pub type Ecef = [f64; 3];

#[inline(always)]
pub fn wgs84_to_ecef(lat_deg: f64, lon_deg: f64, alt_m: f64) -> Ecef {
    let lat = lat_deg.to_radians();
    let lon = lon_deg.to_radians();

    let (sin_lat, cos_lat) = lat.sin_cos();
    let (sin_lon, cos_lon) = lon.sin_cos();

    let n = WGS84_A / (1.0 - WGS84_E2 * sin_lat * sin_lat).sqrt();

    let x = (n + alt_m) * cos_lat * cos_lon;
    let y = (n + alt_m) * cos_lat * sin_lon;
    let z = (n * (1.0 - WGS84_E2) + alt_m) * sin_lat;

    [x, y, z]
}

/// Computes a conservative axis-aligned bounding box in ECEF coordinates for a
/// circle given by a WGS84 [`Point`] and a radius in metres.
///
/// The point's x coordinate is longitude and its y coordinate is latitude.
/// `position` must be valid WGS84 coordinates and `radius` and `alt_m` must be
/// finite.
pub fn aabb_from_circle(position: Point, radius: f64, alt_m: f64) -> AABB<Ecef> {
    let c = wgs84_to_ecef(position.y(), position.x(), alt_m);
    let r = radius + EPSILON;
    AABB::from_bounds(
        [c[0] - r, c[1] - r, c[2] - r],
        [c[0] + r, c[1] + r, c[2] + r],
    )
}

/// Computes a conservative axis-aligned bounding box in ECEF coordinates for a
/// [`Polygon`] of WGS84 longitude/latitude coordinates.
///
/// Polygon x coordinates are longitude and y coordinates are latitude. The
/// caller must ensure that `alt_m` is finite.
///
/// Only the exterior ring is converted. Holes are contained within the
/// exterior ring and cannot expand the polygon's bounding box. An empty
/// polygon yields a point envelope at the equator.
pub fn aabb_for_polygon(polygon: &Polygon, alt_m: f64) -> AABB<Ecef> {
    let coords = &polygon.exterior().0;
    let Some(first) = coords.first() else {
        return AABB::from_point(wgs84_to_ecef(0.0, 0.0, alt_m));
    };

    let first_ecef = wgs84_to_ecef(first.y, first.x, alt_m);
    let mut lower = first_ecef;
    let mut upper = first_ecef;
    let mut previous = *first;
    let mut max_edge_angle = 0.0f64;

    // A closed ring repeats its first vertex at the end. That vertex cannot
    // change the envelope, so skip converting it, but still account for the
    // closing edge.
    let closed = coords.len() > 1 && coords.last() == Some(first);
    let end = if closed {
        coords.len() - 1
    } else {
        coords.len()
    };

    for coord in &coords[1..end] {
        let point = wgs84_to_ecef(coord.y, coord.x, alt_m);
        lower = [
            lower[0].min(point[0]),
            lower[1].min(point[1]),
            lower[2].min(point[2]),
        ];
        upper = [
            upper[0].max(point[0]),
            upper[1].max(point[1]),
            upper[2].max(point[2]),
        ];
        max_edge_angle =
            max_edge_angle.max((coord.x - previous.x).abs() + (coord.y - previous.y).abs());
        previous = *coord;
    }

    if closed {
        max_edge_angle =
            max_edge_angle.max((first.x - previous.x).abs() + (first.y - previous.y).abs());
    }

    // WGS84 -> ECEF is nonlinear, so a box around only two opposite
    // envelope corners can exclude parts of the polygon. Use every vertex
    // and add a curvature margin so the (curved) edges stay inside too.
    let max_edge_angle = max_edge_angle.to_radians();
    let margin = (WGS84_A + alt_m.abs()) * (1.0 - (max_edge_angle * 0.5).cos()) + EPSILON;

    AABB::from_bounds(
        [lower[0] - margin, lower[1] - margin, lower[2] - margin],
        [upper[0] + margin, upper[1] + margin, upper[2] + margin],
    )
}

#[cfg(test)]
mod tests {
    use geo::LineString;

    use super::*;

    fn center(aabb: &AABB<Ecef>) -> Ecef {
        let lower = aabb.lower();
        let upper = aabb.upper();
        [
            (lower[0] + upper[0]) * 0.5,
            (lower[1] + upper[1]) * 0.5,
            (lower[2] + upper[2]) * 0.5,
        ]
    }

    #[test]
    fn circle_uses_longitude_latitude_order() {
        let radius = 1.0;
        let at_origin = center(&aabb_from_circle(Point::new(0.0, 0.0), radius, 0.0));
        assert!((at_origin[0] - WGS84_A).abs() < 1e-6);
        assert!(at_origin[1].abs() < 1e-6);
        assert!(at_origin[2].abs() < 1e-6);

        // 90 degrees east, on the equator: +y in ECEF.
        let east = center(&aabb_from_circle(Point::new(90.0, 0.0), radius, 0.0));
        assert!(east[0].abs() < 1e-6);
        assert!((east[1] - WGS84_A).abs() < 1e-6);
        assert!(east[2].abs() < 1e-6);
    }

    #[test]
    fn empty_polygon_returns_an_equatorial_point_envelope() {
        let polygon = Polygon::new(LineString::new(Vec::new()), Vec::new());

        assert_eq!(
            aabb_for_polygon(&polygon, 100.0),
            AABB::from_point(wgs84_to_ecef(0.0, 0.0, 100.0))
        );
    }

    #[test]
    fn polygon_holes_do_not_expand_the_aabb() {
        let exterior = LineString::from(vec![
            (0.0, 0.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (0.0, 0.0),
        ]);
        let hole = LineString::from(vec![
            (0.2, 0.2),
            (0.8, 0.2),
            (0.8, 0.8),
            (0.2, 0.8),
            (0.2, 0.2),
        ]);

        let with_hole = Polygon::new(exterior.clone(), vec![hole]);
        let without_hole = Polygon::new(exterior, Vec::new());
        let with_hole = aabb_for_polygon(&with_hole, 0.0);
        let without_hole = aabb_for_polygon(&without_hole, 0.0);

        assert_eq!(with_hole.lower(), without_hole.lower());
        assert_eq!(with_hole.upper(), without_hole.upper());
    }

    /// The previous two-pass implementation, kept as a reference for the
    /// fused single-pass version.
    fn reference_aabb(polygon: &Polygon, alt_m: f64) -> AABB<Ecef> {
        if polygon.exterior().0.is_empty() {
            return AABB::from_point(wgs84_to_ecef(0.0, 0.0, alt_m));
        }
        let (lower, upper) = polygon
            .exterior()
            .points()
            .map(|p| wgs84_to_ecef(p.y(), p.x(), alt_m))
            .fold(
                ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
                |(lower, upper), point| {
                    (
                        [
                            lower[0].min(point[0]),
                            lower[1].min(point[1]),
                            lower[2].min(point[2]),
                        ],
                        [
                            upper[0].max(point[0]),
                            upper[1].max(point[1]),
                            upper[2].max(point[2]),
                        ],
                    )
                },
            );
        let max_edge_angle = polygon
            .exterior()
            .lines()
            .fold(0.0f64, |a, line| a.max(line.dx().abs() + line.dy().abs()))
            .to_radians();
        let margin = (WGS84_A + alt_m.abs()) * (1.0 - (max_edge_angle * 0.5).cos()) + EPSILON;

        AABB::from_bounds(
            [lower[0] - margin, lower[1] - margin, lower[2] - margin],
            [upper[0] + margin, upper[1] + margin, upper[2] + margin],
        )
    }

    #[test]
    fn fused_polygon_aabb_matches_the_two_pass_reference() {
        let rings = [
            vec![(13.405, 52.52)],
            vec![(13.40, 52.51), (13.42, 52.51), (13.42, 52.53)],
            vec![
                (13.40, 52.51),
                (13.42, 52.51),
                (13.42, 52.53),
                (13.40, 52.53),
            ],
            vec![
                (13.40, 52.51),
                (13.42, 52.51),
                (13.42, 52.53),
                (13.40, 52.53),
                (13.40, 52.51),
            ],
            vec![
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        ];

        for ring in rings {
            let polygon = Polygon::new(LineString::from(ring), Vec::new());
            for alt in [0.0, 500.0, -300.0] {
                assert_eq!(
                    aabb_for_polygon(&polygon, alt),
                    reference_aabb(&polygon, alt)
                );
            }
        }
    }

    fn contains(aabb: &AABB<Ecef>, p: Ecef) -> bool {
        let (lo, hi) = (aabb.lower(), aabb.upper());
        (0..3).all(|i| lo[i] <= p[i] && p[i] <= hi[i])
    }

    /// Point at ECEF distance `dist_m` from `centre` in the local tangent
    /// plane, at compass `bearing` (radians, clockwise from north). Using ECEF
    /// unit vectors avoids the error of a metres-per-degree approximation.
    fn tangent_point(lon: f64, lat: f64, alt: f64, bearing: f64, dist_m: f64) -> Ecef {
        let (lon, lat) = (lon.to_radians(), lat.to_radians());
        let (sl, cl) = lon.sin_cos();
        let (sp, cp) = lat.sin_cos();
        let east = [-sl, cl, 0.0];
        let north = [-sp * cl, -sp * sl, cp];
        let c = wgs84_to_ecef(lat.to_degrees(), lon.to_degrees(), alt);
        let (sb, cb) = bearing.sin_cos();
        [
            c[0] + dist_m * (cb * north[0] + sb * east[0]),
            c[1] + dist_m * (cb * north[1] + sb * east[1]),
            c[2] + dist_m * (cb * north[2] + sb * east[2]),
        ]
    }

    #[test]
    fn circle_box_contains_every_point_on_its_circumference() {
        let centers = [
            (13.405, 52.52, 0.0),      // Berlin
            (0.0, 0.0, 0.0),           // equator / prime meridian
            (179.9999, 0.0, 0.0),      // antimeridian
            (-179.9999, -10.0, 0.0),   // antimeridian, southern hemisphere
            (-74.0, 40.7, 0.0),        // New York
            (151.2, -33.9, 0.0),       // Sydney
            (0.0, 89.9999, 0.0),       // near the north pole
            (0.0, -89.9999, 0.0),      // near the south pole
            (13.405, 52.52, 10_000.0), // altitude above the surface
            (13.405, 52.52, -400.0),   // altitude below the surface
        ];

        for (lon, lat, alt) in centers {
            for radius in [0.5, 25.0, 300.0] {
                let aabb = aabb_from_circle(Point::new(lon, lat), radius, alt);
                for step in 0..360 {
                    let bearing = (step as f64).to_radians();
                    let p = tangent_point(lon, lat, alt, bearing, radius);
                    assert!(
                        contains(&aabb, p),
                        "point at bearing {step} on circle ({lon}, {lat}, alt {alt}) \
                         with radius {radius} is outside the box"
                    );
                }
            }
        }
    }

    #[test]
    fn zero_radius_circle_is_a_tiny_box_around_its_centre() {
        let aabb = aabb_from_circle(Point::new(13.405, 52.52), 0.0, 0.0);
        let c = wgs84_to_ecef(52.52, 13.405, 0.0);
        assert!(contains(&aabb, c));
        let width = aabb.upper()[0] - aabb.lower()[0];
        assert!((width - 2.0 * EPSILON).abs() < 1e-9);
    }

    #[test]
    fn circle_box_grows_with_radius() {
        let small = aabb_from_circle(Point::new(13.405, 52.52), 10.0, 0.0);
        let large = aabb_from_circle(Point::new(13.405, 52.52), 1000.0, 0.0);
        for i in 0..3 {
            assert!(large.lower()[i] < small.lower()[i]);
            assert!(large.upper()[i] > small.upper()[i]);
        }
    }

    /// Points sampled along every edge of `polygon` (linearly in lon/lat,
    /// which is how `geo` defines the edges) plus its vertices.
    fn edge_samples(polygon: &Polygon) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        for line in polygon.exterior().lines() {
            for step in 0..=64 {
                let t = step as f64 / 64.0;
                out.push((
                    line.start.x + (line.end.x - line.start.x) * t,
                    line.start.y + (line.end.y - line.start.y) * t,
                ));
            }
        }
        out
    }

    fn square(lon0: f64, lat0: f64, lon1: f64, lat1: f64) -> Polygon {
        Polygon::new(
            LineString::from(vec![
                (lon0, lat0),
                (lon1, lat0),
                (lon1, lat1),
                (lon0, lat1),
                (lon0, lat0),
            ]),
            Vec::new(),
        )
    }

    #[test]
    fn polygon_box_contains_sampled_edge_points() {
        let polygons = [
            ("berlin block", square(13.40, 52.51, 13.42, 52.53)),
            ("equator 10 deg", square(0.0, 0.0, 10.0, 10.0)),
            ("north polar cap", square(0.0, 80.0, 90.0, 89.9)),
            ("south polar cap", square(-180.0, -89.9, 180.0, -80.0)),
            ("antimeridian strip", square(179.0, -1.0, -179.0, 1.0)),
            ("large mid-latitude", square(-20.0, 30.0, 40.0, 60.0)),
        ];

        for (name, polygon) in &polygons {
            for alt in [0.0, 500.0, -300.0] {
                let aabb = aabb_for_polygon(polygon, alt);
                for (lon, lat) in edge_samples(polygon) {
                    let p = wgs84_to_ecef(lat, lon, alt);
                    assert!(
                        contains(&aabb, p),
                        "edge point ({lon}, {lat}) of `{name}` at alt {alt} is outside the box"
                    );
                }
            }
        }
    }

    #[test]
    fn polygon_box_contains_all_vertices_of_a_triangle_spanning_the_pole() {
        let triangle = Polygon::new(
            LineString::from(vec![(0.0, 85.0), (120.0, 85.0), (240.0, 85.0), (0.0, 85.0)]),
            Vec::new(),
        );
        let aabb = aabb_for_polygon(&triangle, 0.0);
        for (lon, lat) in edge_samples(&triangle) {
            assert!(contains(&aabb, wgs84_to_ecef(lat, lon, 0.0)));
        }
    }

    #[test]
    fn single_vertex_polygon_is_a_point_envelope_with_margin() {
        let polygon = Polygon::new(LineString::from(vec![(13.405, 52.52)]), Vec::new());
        let aabb = aabb_for_polygon(&polygon, 0.0);
        assert!(contains(&aabb, wgs84_to_ecef(52.52, 13.405, 0.0)));
    }
}
