#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

use std::collections::BTreeMap;

use geo::{Point, Polygon};
use rstar::{AABB, RTree, RTreeObject};
use uuid::Uuid;

use crate::{
    collision::check_candidates,
    wgs84_to_ecef::{WGS84_A, wgs84_to_ecef},
};

mod collision;
mod wgs84_to_ecef;

/// Epsilon of 1 cm for conservative AABBs
const EPSILON: f64 = 10e-3;

/// An entity as stored in the spatial index.
///
/// Values are returned by [`Store::insert`], [`Store::update`] and
/// [`Store::remove`] to describe collisions or the removed entity. Two values
/// compare equal when they refer to the same entity ID.
#[derive(Debug, Clone)]
pub struct GeoObj {
    uuid: Uuid,
    aabb: AABB<[f64; 3]>,
    geometry: Geometry,
}

/// The shape of an entity in WGS84 longitude/latitude coordinates.
#[derive(Debug, Clone)]
pub enum Geometry {
    /// A polygon whose coordinates are longitude/latitude degrees.
    Polygon(Polygon),
    /// A circle whose centre is a longitude/latitude point and whose radius is
    /// measured in metres.
    Circle(Circle),
}

impl Default for Geometry {
    fn default() -> Self {
        Self::Circle(Circle::default())
    }
}

/// A circle on the WGS84 ellipsoid.
///
/// The centre is a longitude/latitude point in degrees and the radius is in
/// metres.
#[derive(Debug, Clone, Copy, Default)]
pub struct Circle {
    pos: Point,
    radius: f64,
}

impl Circle {
    /// Creates a circle from a centre point and a radius in metres.
    pub fn new(pos: Point, radius: f64) -> Self {
        Self { pos, radius }
    }

    /// Returns the centre point in longitude/latitude degrees.
    pub fn pos(&self) -> Point {
        self.pos
    }

    /// Returns the radius in metres.
    pub fn radius(&self) -> f64 {
        self.radius
    }
}

impl GeoObj {
    /// Returns the ID of the entity.
    pub fn id(&self) -> Uuid {
        self.uuid
    }

    /// Returns the geometry of the entity in WGS84 longitude/latitude
    /// coordinates.
    pub fn geometry(&self) -> &Geometry {
        &self.geometry
    }

    /// Creates a stored entity from a polygon and an altitude in metres above
    /// the WGS84 ellipsoid.
    pub fn from_polygon(uuid: Uuid, polygon: Polygon, alt_m: f64) -> Self {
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

        Self {
            uuid,
            aabb,
            geometry: Geometry::Polygon(polygon),
        }
    }

    /// Creates a stored entity from a circle and an altitude in metres above
    /// the WGS84 ellipsoid.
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

/// An entity that can be stored in a [`Store`].
///
/// Entity IDs must be unique within a store.
pub trait Entity {
    /// Returns the unique ID of the entity.
    fn get_id(&self) -> Uuid;

    /// Returns the geometry in WGS84 longitude/latitude coordinates.
    fn get_geometry(&self) -> Geometry;

    /// Returns the altitude in metres above the WGS84 ellipsoid.
    fn get_altitude(&self) -> f64;

    /// Converts the entity into the representation used by the spatial index.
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

/// A spatial store for moving entities with collision detection.
///
/// Entities are indexed in an R-tree by a conservative 3D envelope computed
/// from their WGS84 geometry. [`Store::insert`] and [`Store::update`] return
/// every stored entity that collides with the inserted or moved entity.
pub struct Store<E>
where
    E: Entity,
{
    entities: Vec<E>,
    id_map: BTreeMap<Uuid, usize>,
    store: RTree<GeoObj>,
}

impl<E> Default for Store<E>
where
    E: Entity,
{
    fn default() -> Self {
        Self::new()
    }
}

impl<E> Store<E>
where
    E: Entity,
{
    /// Creates an empty store.
    pub fn new() -> Self {
        Self {
            entities: Vec::new(),
            id_map: BTreeMap::new(),
            store: RTree::new(),
        }
    }

    /// Builds a store from an existing collection in one bulk load.
    ///
    /// If the collection contains duplicate IDs, the last entity for each ID
    /// is kept.
    pub fn from_entities(entities: Vec<E>) -> Self {
        let mut id_map = BTreeMap::new();
        let mut unique = Vec::with_capacity(entities.len());
        for entity in entities {
            let id = entity.get_id();
            match id_map.get(&id).copied() {
                Some(index) => unique[index] = entity,
                None => {
                    id_map.insert(id, unique.len());
                    unique.push(entity);
                }
            }
        }

        Self {
            store: RTree::bulk_load(unique.iter().map(Entity::as_geo_obj).collect()),
            entities: unique,
            id_map,
        }
    }

    /// Inserts an entity and returns every stored entity that collides with
    /// it.
    ///
    /// If an entity with the same ID is already stored, it is replaced as if
    /// by [`Store::update`].
    pub fn insert(&mut self, entity: E) -> Vec<GeoObj> {
        if self.id_map.contains_key(&entity.get_id()) {
            return self.update(entity);
        }

        let geo_obj = entity.as_geo_obj();
        // `locate_in_envelope` only returns entries fully contained in the
        // query box; collisions need every entry whose box *intersects* it.
        let candidates: Vec<&GeoObj> = self
            .store
            .locate_in_envelope_intersecting(geo_obj.aabb)
            .collect();
        let collisions = check_candidates(&geo_obj, candidates);
        self.store.insert(geo_obj);
        self.id_map.insert(entity.get_id(), self.entities.len());
        self.entities.push(entity);
        collisions
    }

    /// Replaces the stored entity with the same ID and returns every other
    /// entity that collides with the new geometry.
    ///
    /// If no entity with this ID exists, the store is left unchanged and an
    /// empty vector is returned.
    pub fn update(&mut self, entity: E) -> Vec<GeoObj> {
        let Some(index) = self.id_map.get(&entity.get_id()).copied() else {
            return Vec::new();
        };
        // The store is keyed by the *old* envelope: removing with the new
        // envelope would fail to find the entry once the entity has moved.
        let old_geo_obj = self.entities[index].as_geo_obj();
        let geo_obj = entity.as_geo_obj();
        self.entities[index] = entity;

        let removed = self.store.remove(&old_geo_obj);
        debug_assert!(removed.is_some(), "entity missing from r-tree");
        let candidates: Vec<&GeoObj> = self
            .store
            .locate_in_envelope_intersecting(geo_obj.aabb)
            .collect();
        let collisions = check_candidates(&geo_obj, candidates);
        self.store.insert(geo_obj);
        collisions
    }

    /// Returns the number of stored entities.
    pub fn len(&self) -> usize {
        self.entities.len()
    }

    /// Returns `true` if the store contains no entities.
    pub fn is_empty(&self) -> bool {
        self.entities.is_empty()
    }

    /// Returns the number of entries in the spatial index.
    ///
    /// This should always equal [`Store::len`]; a mismatch indicates a stale
    /// index entry.
    pub fn tree_len(&self) -> usize {
        self.store.size()
    }

    /// Removes the entity with the given ID and returns it.
    ///
    /// Returns `None` if no entity with this ID is stored.
    pub fn remove(&mut self, uuid: Uuid) -> Option<GeoObj> {
        let index = self.id_map.remove(&uuid)?;
        let entity = self.entities.swap_remove(index);
        let geo_obj = entity.as_geo_obj();

        // The entity that moved into `index` must be remapped.
        if let Some(moved) = self.entities.get(index) {
            self.id_map.insert(moved.get_id(), index);
        }

        self.store.remove(&geo_obj)
    }
}

#[cfg(test)]
mod tests {
    use geo::{Centroid, Contains, LineString, Translate};
    use rstar::Envelope;

    use super::*;

    #[derive(Clone)]
    struct Moving {
        id: Uuid,
        lon: f64,
        lat: f64,
    }

    impl Entity for Moving {
        fn get_id(&self) -> Uuid {
            self.id
        }

        fn get_geometry(&self) -> Geometry {
            Geometry::Circle(Circle::new(Point::new(self.lon, self.lat), 5.0))
        }

        fn get_altitude(&self) -> f64 {
            0.0
        }
    }

    fn moving_entities() -> Vec<Moving> {
        (0..100)
            .map(|i| Moving {
                id: Uuid::from_u128(i),
                lon: 13.4 + (i % 10) as f64 * 0.01,
                lat: 52.5 + (i / 10) as f64 * 0.01,
            })
            .collect()
    }

    #[test]
    fn moving_updates_keep_the_index_in_sync() {
        let mut entities = moving_entities();
        let mut store = Store::from_entities(entities.clone());

        for _ in 0..200 {
            for entity in &mut entities {
                entity.lon += 0.001;
                entity.lat += 0.0005;
                store.update(entity.clone());
            }

            assert_eq!(store.len(), entities.len());
            assert_eq!(store.tree_len(), entities.len());
        }
    }

    #[test]
    fn removal_keeps_the_index_in_sync() {
        let mut entities = moving_entities();
        let mut store = Store::from_entities(entities.clone());

        store.remove(entities[0].id).unwrap();
        // The store uses swap_remove, so the last entity moves to index 0.
        entities.swap_remove(0);
        assert_eq!(store.len(), entities.len());
        assert_eq!(store.tree_len(), entities.len());

        // Updating the entity that was swapped into index 0 must not panic or
        // leave a stale entry behind.
        let mut moved = entities[0].clone();
        moved.lon += 1.0;
        store.update(moved);
        assert_eq!(store.len(), entities.len());
        assert_eq!(store.tree_len(), entities.len());
    }

    #[test]
    fn inserting_an_existing_id_replaces_the_entity() {
        let id = Uuid::from_u128(1);
        let old = Moving {
            id,
            lon: TEST_LON,
            lat: TEST_LAT,
        };
        let new = Moving {
            id,
            lon: TEST_LON + 1.0,
            lat: TEST_LAT + 1.0,
        };

        let mut store = Store::new();
        assert!(store.insert(old.clone()).is_empty());

        // Replacing the entity does not report a collision with its old self.
        assert!(store.insert(new.clone()).is_empty());
        assert_eq!(store.len(), 1);
        assert_eq!(store.tree_len(), 1);

        // The old position is gone from the index.
        let near_old = Moving {
            id: Uuid::from_u128(2),
            lon: old.lon,
            lat: old.lat,
        };
        assert!(store.insert(near_old).is_empty());

        // The new position is indexed.
        let near_new = Moving {
            id: Uuid::from_u128(3),
            lon: new.lon,
            lat: new.lat,
        };
        let collisions = store.insert(near_new);
        assert_eq!(sorted_ids(&collisions), vec![id]);
    }

    #[test]
    fn from_entities_keeps_the_last_duplicate_id() {
        let id = Uuid::from_u128(1);
        let old = Moving {
            id,
            lon: TEST_LON,
            lat: TEST_LAT,
        };
        let new = Moving {
            id,
            lon: TEST_LON + 1.0,
            lat: TEST_LAT + 1.0,
        };

        let store = Store::from_entities(vec![old, new]);
        assert_eq!(store.len(), 1);
        assert_eq!(store.tree_len(), 1);
    }

    const TEST_LON: f64 = 13.405;
    const TEST_LAT: f64 = 52.52;

    #[derive(Clone)]
    struct ShapeEntity {
        id: Uuid,
        geometry: Geometry,
    }

    impl Entity for ShapeEntity {
        fn get_id(&self) -> Uuid {
            self.id
        }

        fn get_geometry(&self) -> Geometry {
            self.geometry.clone()
        }

        fn get_altitude(&self) -> f64 {
            0.0
        }
    }

    fn rect_geometry(min_lon: f64, min_lat: f64, max_lon: f64, max_lat: f64) -> Geometry {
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

    fn donut_geometry(center_lon: f64, center_lat: f64, outer: f64, inner: f64) -> Geometry {
        Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (center_lon - outer, center_lat - outer),
                (center_lon + outer, center_lat - outer),
                (center_lon + outer, center_lat + outer),
                (center_lon - outer, center_lat + outer),
                (center_lon - outer, center_lat - outer),
            ]),
            vec![LineString::from(vec![
                (center_lon - inner, center_lat - inner),
                (center_lon + inner, center_lat - inner),
                (center_lon + inner, center_lat + inner),
                (center_lon - inner, center_lat + inner),
                (center_lon - inner, center_lat - inner),
            ])],
        ))
    }

    /// A deterministic mix of circles, rectangles, triangles and polygons with
    /// holes, dense enough that many of them overlap.
    fn collision_entities() -> Vec<ShapeEntity> {
        let mut entities = Vec::new();
        let step = 0.0018;

        for row in 0..10 {
            for col in 0..10 {
                let lon = TEST_LON + col as f64 * step;
                let lat = TEST_LAT + row as f64 * step;
                let n = row * 10 + col;
                let id = Uuid::from_u128(10_000 + n as u128);

                let geometry = match n % 5 {
                    0 => Geometry::Circle(Circle::new(
                        Point::new(lon, lat),
                        20.0 + (n % 7) as f64 * 10.0,
                    )),
                    1 => rect_geometry(lon - 0.0004, lat - 0.0003, lon + 0.0005, lat + 0.0004),
                    2 => Geometry::Polygon(Polygon::new(
                        LineString::from(vec![
                            (lon, lat - 0.0005),
                            (lon + 0.0006, lat + 0.0003),
                            (lon - 0.0004, lat + 0.0005),
                            (lon, lat - 0.0005),
                        ]),
                        Vec::new(),
                    )),
                    3 => donut_geometry(lon, lat, 0.0007, 0.0003),
                    _ => rect_geometry(lon - 0.0002, lat - 0.0006, lon + 0.0007, lat + 0.0002),
                };

                entities.push(ShapeEntity { id, geometry });
            }
        }

        entities
    }

    fn sorted_ids(objs: &[GeoObj]) -> Vec<Uuid> {
        let mut ids: Vec<Uuid> = objs.iter().map(|obj| obj.uuid).collect();
        ids.sort_unstable();
        ids
    }

    fn brute_force_ids(
        entities: &[ShapeEntity],
        geometry: &Geometry,
        skip: Option<usize>,
    ) -> Vec<Uuid> {
        let mut ids: Vec<Uuid> = entities
            .iter()
            .enumerate()
            .filter(|(index, other)| {
                Some(*index) != skip && geometry.check_collision(&other.geometry)
            })
            .map(|(_, other)| other.id)
            .collect();
        ids.sort_unstable();
        ids
    }

    #[test]
    fn insert_finds_collision_in_the_middle_of_a_polygon_edge() {
        let polygon_id = Uuid::from_u128(1);
        let circle_id = Uuid::from_u128(2);
        let polygon = ShapeEntity {
            id: polygon_id,
            geometry: rect_geometry(TEST_LON, TEST_LAT, TEST_LON + 0.01, TEST_LAT + 0.01),
        };
        // 11 m below the south edge: outside the polygon, far away from every
        // vertex, but clearly overlapping the edge.
        let circle = ShapeEntity {
            id: circle_id,
            geometry: Geometry::Circle(Circle::new(
                Point::new(TEST_LON + 0.005, TEST_LAT - 0.0001),
                20.0,
            )),
        };

        let mut store = Store::new();
        assert!(store.insert(polygon).is_empty());

        let collisions = store.insert(circle);
        assert_eq!(sorted_ids(&collisions), vec![polygon_id]);
    }

    #[test]
    fn insert_finds_collision_with_a_thin_polygon_at_an_edge() {
        let first_id = Uuid::from_u128(1);
        let second_id = Uuid::from_u128(2);
        let first = ShapeEntity {
            id: first_id,
            geometry: rect_geometry(TEST_LON, TEST_LAT, TEST_LON + 0.01, TEST_LAT + 0.01),
        };
        // Only overlaps the bottom ~11 m of the first polygon, where the old
        // two-corner ECEF envelope was narrower than the geometry.
        let second = ShapeEntity {
            id: second_id,
            geometry: rect_geometry(
                TEST_LON + 0.004,
                TEST_LAT - 0.00005,
                TEST_LON + 0.006,
                TEST_LAT + 0.0001,
            ),
        };

        let mut store = Store::new();
        assert!(store.insert(first).is_empty());

        let collisions = store.insert(second);
        assert_eq!(sorted_ids(&collisions), vec![first_id]);
    }

    #[test]
    fn update_finds_collision_with_a_polygon_edge() {
        let polygon_id = Uuid::from_u128(1);
        let circle_id = Uuid::from_u128(2);
        let polygon = ShapeEntity {
            id: polygon_id,
            geometry: rect_geometry(TEST_LON, TEST_LAT, TEST_LON + 0.01, TEST_LAT + 0.01),
        };
        let mut circle = ShapeEntity {
            id: circle_id,
            geometry: Geometry::Circle(Circle::new(
                Point::new(TEST_LON + 10.0, TEST_LAT + 10.0),
                20.0,
            )),
        };

        let mut store = Store::new();
        store.insert(polygon);
        assert!(store.insert(circle.clone()).is_empty());

        circle.geometry = Geometry::Circle(Circle::new(
            Point::new(TEST_LON + 0.005, TEST_LAT - 0.0001),
            20.0,
        ));
        let collisions = store.update(circle);
        assert_eq!(sorted_ids(&collisions), vec![polygon_id]);
    }

    #[test]
    fn polygon_envelope_contains_vertices_edges_and_interior() {
        let polygons = [
            Polygon::new(
                LineString::from(vec![
                    (0.0, 0.0),
                    (0.02, 0.0),
                    (0.01, 0.02),
                    (0.0, 0.02),
                    (0.0, 0.0),
                ]),
                vec![],
            ),
            // Large polygon crossing the equator: interior points can be
            // further from the earth's centre than any vertex.
            Polygon::new(
                LineString::from(vec![
                    (-20.0, -10.0),
                    (20.0, 10.0),
                    (0.0, 30.0),
                    (-20.0, -10.0),
                ]),
                vec![],
            ),
        ];

        for (index, polygon) in polygons.iter().enumerate() {
            let obj =
                GeoObj::from_polygon(Uuid::from_u128(7 + index as u128), polygon.clone(), 500.0);

            for line in polygon.exterior().lines() {
                for step in 0..=100 {
                    let t = step as f64 / 100.0;
                    let lon = line.start.x + (line.end.x - line.start.x) * t;
                    let lat = line.start.y + (line.end.y - line.start.y) * t;
                    let point = wgs84_to_ecef(lat, lon, 500.0);
                    assert!(
                        obj.aabb.contains_point(&point),
                        "envelope does not contain edge point ({lon}, {lat}): {point:?}"
                    );
                }
            }

            // Sample the polygon interior, including the equator and the
            // centroid.
            let centroid = polygon.centroid().unwrap();
            let samples = [
                (centroid.x(), centroid.y()),
                (-5.0, 0.0),
                (0.0, 5.0),
                (0.0, 15.0),
                (-5.0, 5.0),
            ];
            for (lon, lat) in samples {
                if !polygon.contains(&Point::new(lon, lat)) {
                    continue;
                }
                let point = wgs84_to_ecef(lat, lon, 500.0);
                assert!(
                    obj.aabb.contains_point(&point),
                    "envelope does not contain interior point ({lon}, {lat}): {point:?}"
                );
            }
        }
    }

    #[test]
    fn store_insert_never_drops_a_collision() {
        let entities = collision_entities();
        let mut store = Store::new();
        let mut inserted: Vec<ShapeEntity> = Vec::new();
        let mut collision_count = 0;

        for entity in entities {
            let expected = brute_force_ids(&inserted, &entity.geometry, None);
            let actual = sorted_ids(&store.insert(entity.clone()));

            collision_count += actual.len();
            assert_eq!(
                actual, expected,
                "insertion of {} reported a different collision set",
                entity.id
            );

            inserted.push(entity);
        }

        assert!(
            collision_count > 0,
            "test data produced no collisions at all"
        );
        assert_eq!(store.len(), inserted.len());
        assert_eq!(store.tree_len(), inserted.len());
    }

    #[test]
    fn store_update_never_drops_a_collision() {
        let mut current = collision_entities();
        let mut store = Store::from_entities(current.clone());

        for index in (0..current.len()).step_by(3) {
            let mut moved = current[index].clone();
            let translation = (0.0009, 0.0004);

            moved.geometry = match &moved.geometry {
                Geometry::Circle(circle) => Geometry::Circle(Circle::new(
                    Point::new(
                        circle.pos.x() + translation.0,
                        circle.pos.y() + translation.1,
                    ),
                    circle.radius,
                )),
                Geometry::Polygon(polygon) => {
                    Geometry::Polygon(polygon.translate(translation.0, translation.1))
                }
            };

            let expected = brute_force_ids(&current, &moved.geometry, Some(index));
            let actual = sorted_ids(&store.update(moved.clone()));

            assert_eq!(
                actual, expected,
                "update of {} reported a different collision set",
                moved.id
            );

            current[index] = moved;
        }

        assert_eq!(store.len(), current.len());
        assert_eq!(store.tree_len(), current.len());
    }
}
