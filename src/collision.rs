use geo::{Intersects, Polygon, VincentyDistance, Within};
use rayon::iter::{IntoParallelIterator, ParallelIterator};

use crate::{Circle, GeoObj, Geometry};

fn collision_exact_circle_circle(a: &Circle, b: &Circle) -> bool {
    a.pos.vincenty_distance(&b.pos).unwrap_or(f64::MAX) <= a.radius + b.radius
}
fn collision_exact_polygon_circle(p: &Polygon, c: &Circle) -> bool {
    c.pos.is_within(p)
        | p.exterior()
            .points()
            .any(|p| p.vincenty_distance(&c.pos).unwrap_or(f64::MAX) <= c.radius)
}
fn collision_exact_polygon_polygon(p: &Polygon, c: &Polygon) -> bool {
    p.intersects(c)
}

impl Geometry {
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
