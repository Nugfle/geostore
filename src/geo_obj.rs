use std::{fmt::Debug, hash::Hash};

use crate::wgs84_to_ecef::{WGS84_A, wgs84_to_ecef};
use geo::{Point, Polygon};
use rstar::AABB;

/// Epsilon of 1 cm for conservative AABBs
const EPSILON: f64 = 10e-3;

/// An entity as stored in the spatial index.
///
/// Values are returned by [`Store::insert`], [`Store::update`] and
/// [`Store::remove`] to describe collisions or the removed entity. Two values
/// compare equal when they refer to the same entity ID.
pub trait GeoObj: Clone + Debug {
    /// The unique identifier of the GeoObj
    type Key: Eq + Hash + Clone;
    /// get a reference to the unique identifier of the GeoObj
    fn get_id(&self) -> &Self::Key;
    /// get the conservative bounding box of the GeoObj
    fn get_aabb(&self) -> AABB<[f64; 3]>;
}

/// computes a consvervative axis aligned bounding box in ecef coordinates for a [`Polygon`] of
/// wgs84 coordinates.
pub fn aabb_for_polygon(polygon: &Polygon, alt_m: f64) -> AABB<[f64; 3]> {
    let ecef_points: Vec<[f64; 3]> = polygon
        .exterior()
        .points()
        .chain(polygon.interiors().iter().flat_map(|ring| ring.points()))
        .map(|p| wgs84_to_ecef(p.y(), p.x(), alt_m))
        .collect();

    // WGS84 -> ECEF is nonlinear, so a box around only two opposite
    // envelope corners can exclude parts of the polygon. Use every vertex
    // and add a curvature margin so the (curved) edges stay inside too.
    let mut max_edge_angle: f64 = 0.0;
    for line in polygon
        .exterior()
        .lines()
        .chain(polygon.interiors().iter().flat_map(|ring| ring.lines()))
    {
        let dlat = (line.end.y - line.start.y).abs().to_radians();
        let dlon = (line.end.x - line.start.x).abs().to_radians();
        max_edge_angle = max_edge_angle.max(dlat + dlon);
    }
    let margin = (WGS84_A + alt_m.abs()) * (1.0 - (max_edge_angle / 2.0).cos()) + EPSILON;

    let aabb = if ecef_points.is_empty() {
        AABB::from_point(wgs84_to_ecef(0.0, 0.0, alt_m))
    } else {
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        for point in ecef_points {
            for axis in 0..3 {
                lower[axis] = lower[axis].min(point[axis] - margin);
                upper[axis] = upper[axis].max(point[axis] + margin);
            }
        }
        AABB::from_corners(lower, upper)
    };
    aabb
}

/// computes a consvervative axis aligned bounding box in ecef coordinates for a Circle given by a
/// [`Point`] in wgs84 and radius in meters
pub fn aabb_from_circle(position: Point, radius: f64, alt_m: f64) -> AABB<[f64; 3]> {
    let c = wgs84_to_ecef(position.y(), position.x(), alt_m);
    let r = radius + EPSILON;
    let aabb = AABB::from_corners(
        [c[0] - r, c[1] - r, c[2] - r],
        [c[0] + r, c[1] + r, c[2] + r],
    );
    aabb
}
