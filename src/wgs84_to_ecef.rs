use geo::{HasDimensions, Point, Polygon};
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
    if polygon.exterior().is_empty() {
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

    // WGS84 -> ECEF is nonlinear, so a box around only two opposite
    // envelope corners can exclude parts of the polygon. Use every vertex
    // and add a curvature margin so the (curved) edges stay inside too.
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
}
