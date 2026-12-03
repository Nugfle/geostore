use std::collections::BTreeMap;

use geo::{Point, Polygon};
use rstar::{AABB, RTree, RTreeObject};
use uuid::Uuid;

use crate::{collision::check_candidates, wgs84_to_ecef::wgs84_to_ecef};

mod collision;
mod wgs84_to_ecef;

/// Epsilon of 1 cm for conservative AABBs
const EPSILON: f64 = 10e-3;

#[derive(Debug, Clone)]
pub struct GeoObj {
    uuid: Uuid,
    aabb: AABB<[f64; 3]>,
    geometry: Geometry,
}

#[derive(Debug, Clone)]
pub enum Geometry {
    Polygon(Polygon),
    Circle(Circle),
}

impl Default for Geometry {
    fn default() -> Self {
        Self::Circle(Circle::default())
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct Circle {
    pos: Point,
    radius: f64,
}

impl GeoObj {
    pub fn from_polygon(uuid: Uuid, polygon: Polygon, alt_m: f64) -> Self {
        let wgs84_aabb = polygon.envelope();
        let lower = wgs84_aabb.lower();
        let upper = wgs84_aabb.upper();
        let lower = wgs84_to_ecef(lower.y(), lower.x(), alt_m);
        let upper = wgs84_to_ecef(upper.y(), upper.x(), alt_m);
        let aabb = AABB::from_corners(lower, upper);
        Self {
            uuid,
            aabb,
            geometry: Geometry::Polygon(polygon),
        }
    }
    pub fn from_circle(uuid: Uuid, circle: Circle, alt_m: f64) -> Self {
        let c = wgs84_to_ecef(circle.pos.y(), circle.pos.x(), alt_m);
        let r = circle.radius + EPSILON;
        let aabb = AABB::from_corners(
            [c[0] - r, c[1] - r, c[2] - r],
            [c[0] + r, c[1] + r, c[2] + r],
        );
        Self {
            uuid,
            aabb,
            geometry: Geometry::Circle(circle),
        }
    }
}

impl PartialEq for GeoObj {
    fn eq(&self, other: &Self) -> bool {
        self.uuid == other.uuid
    }
}

impl RTreeObject for GeoObj {
    type Envelope = AABB<[f64; 3]>;
    fn envelope(&self) -> Self::Envelope {
        self.aabb
    }
}

pub trait Entity {
    fn get_id(&self) -> Uuid;
    fn get_geometry(&self) -> Geometry;
    fn get_altitude(&self) -> f64;

    fn as_geo_obj(&self) -> GeoObj
    where
        Self: Sized,
    {
        match self.get_geometry() {
            Geometry::Circle(c) => GeoObj::from_circle(self.get_id(), c, self.get_altitude()),
            Geometry::Polygon(p) => GeoObj::from_polygon(self.get_id(), p, self.get_altitude()),
        }
    }
}

pub struct Store<E>
where
    E: Entity,
{
    entities: Vec<E>,
    id_map: BTreeMap<Uuid, usize>,
    store: RTree<GeoObj>,
}

impl<E> Store<E>
where
    E: Entity,
{
    pub fn new() -> Self {
        Self {
            entities: Vec::new(),
            id_map: BTreeMap::new(),
            store: RTree::new(),
        }
    }
    pub fn from_entities(entities: Vec<E>) -> Self {
        Self {
            id_map: entities
                .iter()
                .enumerate()
                .map(|(i, e)| (e.get_id(), i))
                .collect(),
            store: RTree::bulk_load(entities.iter().map(Entity::as_geo_obj).collect()),
            entities,
        }
    }
    pub fn insert(&mut self, entity: E) -> Vec<GeoObj> {
        let geo_obj = entity.as_geo_obj();
        let candidates: Vec<&GeoObj> = self.store.locate_in_envelope(geo_obj.aabb).collect();
        let collisions = check_candidates(&geo_obj, candidates);
        self.store.insert(geo_obj);
        self.id_map.insert(entity.get_id(), self.entities.len());
        self.entities.push(entity);
        collisions
    }
    pub fn update(&mut self, entity: E) -> Vec<GeoObj> {
        let geo_obj = entity.as_geo_obj();

        let Some(index) = self.id_map.get(&geo_obj.uuid) else {
            return Vec::new();
        };
        self.entities[*index] = entity;

        self.store.remove(&geo_obj);
        let candidates: Vec<&GeoObj> = self.store.locate_in_envelope(geo_obj.aabb).collect();
        let collisions = check_candidates(&geo_obj, candidates);
        self.store.insert(geo_obj);
        collisions
    }
    pub fn remov(&mut self, uuid: Uuid) -> Option<GeoObj> {
        let Some(index) = self.id_map.remove(&uuid) else {
            return None;
        };
        self.entities.remove(index);
        let dummy = GeoObj {
            uuid,
            aabb: AABB::from_point([0.0, 0.0, 0.0]),
            geometry: Geometry::default(),
        };
        self.store.remove(&dummy)
    }
}
