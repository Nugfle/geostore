use geo::line_measures::{Distance, Geodesic};
use geo::{Closest, HaversineClosestPoint, Intersects, Polygon};
use rayon::iter::{IntoParallelIterator, ParallelIterator};

use crate::{Circle, GeoObj, Geometry};

fn collision_exact_circle_circle(a: &Circle, b: &Circle) -> bool {
    // `Geodesic` also handles antipodal points, where Vincenty fails to
    // converge and would previously have been treated as "infinitely far".
    Geodesic.distance(a.pos, b.pos) <= a.radius + b.radius
}

fn collision_exact_polygon_circle(p: &Polygon, c: &Circle) -> bool {
    // Also covers the boundary: a circle centred exactly on an edge still
    // collides with the polygon.
    if p.intersects(&c.pos) {
        return true;
    }

    // Checking only the polygon's vertices is not enough: a circle can overlap
    // the middle of an edge without containing either endpoint. Find the
    // closest point on the polygon boundary (including holes) instead.
    match p.haversine_closest_point(&c.pos) {
        Closest::Intersection(_) => true,
        Closest::SinglePoint(closest) => Geodesic.distance(closest, c.pos) <= c.radius,
        Closest::Indeterminate => false,
    }
}

fn collision_exact_polygon_polygon(p: &Polygon, c: &Polygon) -> bool {
    p.intersects(c)
}

impl Geometry {
    /// Returns `true` if this geometry intersects or touches `other`.
    ///
    /// Both geometries must use WGS84 longitude/latitude coordinates.
    pub fn check_collision(&self, other: &Self) -> bool {
        match (self, other) {
            (Geometry::Circle(s), Geometry::Circle(o)) => collision_exact_circle_circle(s, o),
            (Geometry::Circle(c), Geometry::Polygon(p)) => collision_exact_polygon_circle(p, c),
            (Geometry::Polygon(p), Geometry::Circle(c)) => collision_exact_polygon_circle(p, c),
            (Geometry::Polygon(s), Geometry::Polygon(o)) => collision_exact_polygon_polygon(s, o),
        }
    }
}

pub fn check_candidates(a: &GeoObj, candidates: Vec<&GeoObj>) -> Vec<GeoObj> {
    candidates
        .into_par_iter()
        .filter(|c| a.geometry.check_collision(&c.geometry))
        .cloned()
        .collect()
}

#[cfg(test)]
mod tests {
    use geo::{LineString, Point, Polygon};

    use super::*;

    const LAT: f64 = 52.52;
    const LON: f64 = 13.405;

    fn circle(lon: f64, lat: f64, radius: f64) -> Geometry {
        Geometry::Circle(Circle::new(Point::new(lon, lat), radius))
    }

    fn rect(min_lon: f64, min_lat: f64, max_lon: f64, max_lat: f64) -> Geometry {
        Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (min_lon, min_lat),
                (max_lon, min_lat),
                (max_lon, max_lat),
                (min_lon, max_lat),
                (min_lon, min_lat),
            ]),
            Vec::new(),
        ))
    }

    fn rect_with_hole(outer: (f64, f64, f64, f64), hole: (f64, f64, f64, f64)) -> Geometry {
        let (min_lon, min_lat, max_lon, max_lat) = outer;
        let (hole_min_lon, hole_min_lat, hole_max_lon, hole_max_lat) = hole;
        Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (min_lon, min_lat),
                (max_lon, min_lat),
                (max_lon, max_lat),
                (min_lon, max_lat),
                (min_lon, min_lat),
            ]),
            vec![LineString::from(vec![
                (hole_min_lon, hole_min_lat),
                (hole_max_lon, hole_min_lat),
                (hole_max_lon, hole_max_lat),
                (hole_min_lon, hole_max_lat),
                (hole_min_lon, hole_min_lat),
            ])],
        ))
    }

    fn assert_collides(a: &Geometry, b: &Geometry) {
        assert!(
            a.check_collision(b),
            "expected collision between {a:?} and {b:?}"
        );
        assert!(
            b.check_collision(a),
            "collision check must be symmetric for {a:?} and {b:?}"
        );
    }

    fn assert_disjoint(a: &Geometry, b: &Geometry) {
        assert!(
            !a.check_collision(b),
            "expected no collision between {a:?} and {b:?}"
        );
        assert!(
            !b.check_collision(a),
            "collision check must be symmetric for {a:?} and {b:?}"
        );
    }

    /// Converts a local east/north offset in metres to a lon/lat position at
    /// the reference latitude.
    fn offset(lon: f64, lat: f64, east_m: f64, north_m: f64) -> (f64, f64) {
        let dlat = north_m / 111_320.0;
        let dlon = east_m / (111_320.0 * lat.to_radians().cos());
        (lon + dlon, lat + dlat)
    }

    #[test]
    fn circle_circle_all_relationships() {
        // Same centre, zero radius: a point collides with itself.
        assert_collides(&circle(LON, LAT, 0.0), &circle(LON, LAT, 0.0));

        // One circle contains the other.
        assert_collides(&circle(LON, LAT, 100.0), &circle(LON, LAT, 10.0));

        // Partially overlapping circles.
        assert_collides(&circle(LON, LAT, 100.0), &circle(LON, LAT + 0.001, 50.0));

        // Externally tangent circles.
        let (lon_b, lat_b) = offset(LON, LAT, 0.0, 1_000.0);
        let d = Geodesic.distance(Point::new(LON, LAT), Point::new(lon_b, lat_b));
        assert_collides(&circle(LON, LAT, d / 2.0), &circle(lon_b, lat_b, d / 2.0));

        // Just outside each other.
        assert_disjoint(
            &circle(LON, LAT, d / 2.0 - 0.01),
            &circle(lon_b, lat_b, d / 2.0 - 0.01),
        );

        // Far apart.
        assert_disjoint(&circle(LON, LAT, 10.0), &circle(LON + 1.0, LAT + 1.0, 10.0));
    }

    #[test]
    fn circle_circle_handles_antipodal_centres() {
        // Vincenty's formula does not converge for antipodal points. Large
        // circles around them still collide, so this must not be treated as
        // an infinite distance.
        let d = Geodesic.distance(Point::new(0.0, 0.0), Point::new(180.0, 0.0));
        let half = d / 2.0;

        assert_collides(
            &circle(0.0, 0.0, half + 1.0),
            &circle(180.0, 0.0, half + 1.0),
        );
        assert_disjoint(
            &circle(0.0, 0.0, half - 1.0),
            &circle(180.0, 0.0, half - 1.0),
        );
    }

    #[test]
    fn polygon_circle_all_relationships() {
        let square = rect(0.0, 0.0, 0.01, 0.01);

        // Circle centre inside the polygon.
        assert_collides(&square, &circle(0.005, 0.005, 10.0));

        // Circle contains the whole polygon but its centre is outside.
        assert_collides(&square, &circle(0.02, 0.005, 2_000.0));

        // Circle overlaps the middle of an edge: no polygon vertex is within
        // the radius and the centre is outside the polygon.
        assert_collides(&square, &circle(0.005, -0.0001, 20.0));

        // Same, at a latitude where longitude degrees are much shorter.
        let high_lat_square = rect(LON, LAT, LON + 0.01, LAT + 0.01);
        assert_collides(&high_lat_square, &circle(LON + 0.005, LAT - 0.0001, 20.0));

        // Circle centre exactly on the boundary.
        assert_collides(&square, &circle(0.0, 0.005, 0.001));

        // Circle touches an edge from the outside.
        let (lon_c, lat_c) = offset(0.005, 0.0, 0.0, -200.0);
        let d = Geodesic.distance(Point::new(lon_c, lat_c), Point::new(0.005, 0.0));
        assert_collides(&square, &circle(lon_c, lat_c, d + 0.01));

        // Circle just misses the edge.
        assert_disjoint(&square, &circle(lon_c, lat_c, d - 0.01));

        // Circle overlaps a corner.
        let (lon_c, lat_c) = offset(0.0, 0.0, -10.0, -10.0);
        assert_collides(&square, &circle(lon_c, lat_c, 20.0));

        // Circle completely outside.
        assert_disjoint(&square, &circle(1.0, 1.0, 10.0));

        // Degenerate circle (point) inside and outside.
        assert_collides(&square, &circle(0.005, 0.005, 0.0));
        assert_disjoint(&square, &circle(1.0, 1.0, 0.0));
    }

    #[test]
    fn polygon_circle_respects_holes() {
        let donut = rect_with_hole((0.0, 0.0, 0.02, 0.02), (0.005, 0.005, 0.015, 0.015));

        // Entirely inside the hole: no collision with the polygon material.
        assert_disjoint(&donut, &circle(0.01, 0.01, 10.0));

        // Inside the hole but touching its boundary (the hole edge is ~556 m
        // from the centre).
        assert_collides(&donut, &circle(0.01, 0.01, 600.0));

        // In the polygon material.
        assert_collides(&donut, &circle(0.002, 0.01, 10.0));

        // Outside the outer ring.
        assert_disjoint(&donut, &circle(0.03, 0.01, 10.0));

        // Outside the outer ring but close enough to touch it.
        let (lon_c, lat_c) = offset(0.02, 0.01, 10.0, 0.0);
        assert_collides(&donut, &circle(lon_c, lat_c, 20.0));
    }

    #[test]
    fn polygon_polygon_all_relationships() {
        let a = rect(0.0, 0.0, 0.01, 0.01);

        // Identical polygons.
        assert_collides(&a, &rect(0.0, 0.0, 0.01, 0.01));

        // Identical with reversed winding.
        let reversed = Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (0.0, 0.0),
                (0.0, 0.01),
                (0.01, 0.01),
                (0.01, 0.0),
                (0.0, 0.0),
            ]),
            Vec::new(),
        ));
        assert_collides(&a, &reversed);

        // Containment.
        assert_collides(&a, &rect(0.002, 0.002, 0.008, 0.008));

        // Partial overlap.
        assert_collides(&a, &rect(0.005, 0.005, 0.015, 0.015));

        // Cross shape: every vertex is outside the other polygon, only edges
        // intersect.
        let horizontal = rect(-0.01, -0.0025, 0.01, 0.0025);
        let vertical = rect(-0.0025, -0.01, 0.0025, 0.01);
        assert_collides(&horizontal, &vertical);

        // Shared edge.
        assert_collides(&a, &rect(0.01, 0.0, 0.02, 0.01));

        // Touching at a single vertex.
        assert_collides(&a, &rect(0.01, 0.01, 0.02, 0.02));

        // Tiny gap.
        assert_disjoint(&a, &rect(0.010001, 0.010001, 0.02, 0.02));

        // Completely disjoint.
        assert_disjoint(&a, &rect(1.0, 1.0, 2.0, 2.0));
    }

    #[test]
    fn polygon_polygon_respects_holes() {
        let donut = rect_with_hole((0.0, 0.0, 0.02, 0.02), (0.005, 0.005, 0.015, 0.015));

        // Entirely inside the hole.
        assert_disjoint(&donut, &rect(0.008, 0.008, 0.012, 0.012));

        // Overlapping the hole boundary.
        assert_collides(&donut, &rect(0.01, 0.01, 0.02, 0.02));

        // Inside the polygon material.
        assert_collides(&donut, &rect(0.001, 0.001, 0.003, 0.003));
    }
}
