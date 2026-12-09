#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

use hashbrown::HashMap;
use rstar::{RTree, RTreeObject, iterators::LocateInEnvelopeIntersecting};

pub use crate::geo_obj::{GeoObj, aabb_for_polygon, aabb_from_circle};
use crate::wgs84_to_ecef::Ecef;
pub use rstar::AABB;

mod geo_obj;
mod wgs84_to_ecef;

/// Iterator over Items intersecting the Envelope of the Query
pub struct QueryIter<'a, O>
where
    O: GeoObj,
{
    store: &'a HashMap<O::Key, O>,
    inner: LocateInEnvelopeIntersecting<'a, IndexNode<O::Key>>,
}

impl<'a, O> QueryIter<'a, O>
where
    O: GeoObj,
{
    fn new(
        store: &'a HashMap<O::Key, O>,
        inner: LocateInEnvelopeIntersecting<'a, IndexNode<O::Key>>,
    ) -> Self {
        Self { store, inner }
    }
}

impl<'a, O> Iterator for QueryIter<'a, O>
where
    O: GeoObj,
{
    type Item = &'a O;
    fn next(&mut self) -> Option<Self::Item> {
        self.inner.next().map(|i| self.store.get(&i.id))?
    }
}

/// An entry in the spatial index.
///
/// The R-tree only stores an entity's ID and envelope. The entity itself is
/// owned by the store's ID map and is never duplicated in the index.
struct IndexNode<K> {
    id: K,
    aabb: AABB<Ecef>,
}

impl<K> RTreeObject for IndexNode<K> {
    type Envelope = AABB<Ecef>;

    fn envelope(&self) -> Self::Envelope {
        self.aabb
    }
}

impl<K: PartialEq> PartialEq for IndexNode<K> {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
    }
}

/// A spatial store for moving entities.
///
/// Entities are indexed in an R-tree by a conservative 3D envelope computed
/// from their WGS84 geometry. [`Store::insert`] and [`Store::update`] return
/// every stored entity whose envelope intersects the inserted or moved
/// entity's envelope.
///
/// These are candidates only: the store does not perform exact geometry
/// checks. Callers can run their own geometry tests on the returned entities,
/// or use [`Store::query_filtered`] with a predicate that performs the check.
///
/// The ID map owns every entity. The R-tree only stores each entity's ID and
/// envelope, which keeps the index small and avoids owning or borrowing the
/// map's values.
pub struct Store<O>
where
    O: GeoObj,
{
    store: RTree<IndexNode<O::Key>>,
    id_map: HashMap<O::Key, O>,
}

impl<O> Default for Store<O>
where
    O: GeoObj,
{
    fn default() -> Self {
        Self::new()
    }
}

impl<O> Store<O>
where
    O: GeoObj,
{
    /// Creates an empty store.
    pub fn new() -> Self {
        Self {
            store: RTree::new(),
            id_map: HashMap::new(),
        }
    }

    /// Builds a store from an existing collection in one bulk load.
    ///
    /// If the collection contains duplicate IDs, the last entity for each ID
    /// is kept.
    pub fn from_entities<I>(entities: I) -> Self
    where
        I: IntoIterator,
        I::Item: Into<O>,
    {
        let mut id_map = HashMap::new();
        entities.into_iter().for_each(|entity| {
            let obj: O = entity.into();
            id_map.insert(obj.get_id().clone(), obj);
        });

        let nodes = id_map
            .values()
            .map(|obj| IndexNode {
                id: obj.get_id().clone(),
                aabb: obj.get_aabb(),
            })
            .collect();

        Self {
            store: RTree::bulk_load(nodes),
            id_map,
        }
    }

    /// Inserts an entity.
    ///
    /// Entities whose envelopes intersect the new entity can be retrieved with
    /// [`Store::query_filtered`]. They are candidates only; run an exact
    /// geometry check if one is needed.
    ///
    /// If an entity with the same ID is already stored, it is replaced as if
    /// by [`Store::update`].
    pub fn insert<E>(&mut self, entity: E)
    where
        E: Into<O>,
    {
        let obj: O = entity.into();
        let id = obj.get_id().clone();
        if self.id_map.contains_key(&id) {
            return self.replace(obj);
        }

        let aabb = obj.get_aabb();
        self.id_map.insert(id.clone(), obj);
        self.store.insert(IndexNode { id: id, aabb });
    }

    /// Replaces the stored entity with the same ID.
    ///
    /// Entities whose envelopes intersect the new geometry can be retrieved
    /// with [`Store::query_filtered`]. They are candidates only; run an exact
    /// geometry check if one is needed.
    ///
    /// If no entity with this ID exists, the store is left unchanged.
    pub fn update<E>(&mut self, entity: E)
    where
        E: Into<O>,
    {
        self.replace(entity.into())
    }

    fn replace(&mut self, obj: O) {
        let id = obj.get_id().clone();
        let Some(old_aabb) = self.id_map.get(&id).map(|old| old.get_aabb()) else {
            return;
        };

        self.store.remove(&IndexNode {
            id: id.clone(),
            aabb: old_aabb,
        });

        let aabb = obj.get_aabb();
        self.id_map.insert(id.clone(), obj);
        self.store.insert(IndexNode { id: id, aabb });
    }

    /// Returns the entities whose envelopes intersect `aabb`, filtered by
    /// `filter`.
    ///
    /// `aabb` is in ECEF coordinates. The filter runs only for envelope
    /// candidates and may capture external state, for example to run an exact
    /// geometry check against a query geometry.
    pub fn query_filtered<F>(&self, aabb: AABB<Ecef>, filter: F) -> Vec<&O>
    where
        F: Fn(&O) -> bool,
    {
        self.query(aabb).filter(|o| filter(*o)).collect()
    }

    /// Returns all entities whose envelopes intersect `aabb`, excluding the entity with `id`.
    /// `aabb` is in Ecef coordinates.
    pub fn get_intersection_exluding_id(&self, aabb: AABB<Ecef>, id: &O::Key) -> Vec<&O> {
        self.query_filtered(aabb, |obj| obj.get_id() != id)
    }

    /// Returns all entities whose envelopes intersect `aabb`.
    pub fn query_unfiltered(&self, aabb: AABB<Ecef>) -> Vec<&O> {
        self.query(aabb).collect()
    }

    /// Returns an iterator over all items intersecting with the aabb
    pub fn query<'a>(&'a self, aabb: AABB<Ecef>) -> QueryIter<'a, O> {
        QueryIter::new(
            &self.id_map,
            self.store.locate_in_envelope_intersecting(aabb),
        )
    }

    /// Returns the entity with the given ID.
    pub fn get(&self, id: &O::Key) -> Option<&O> {
        self.id_map.get(id)
    }

    /// Returns the number of stored entities.
    pub fn len(&self) -> usize {
        self.id_map.len()
    }

    /// Returns `true` if the store contains no entities.
    pub fn is_empty(&self) -> bool {
        self.id_map.is_empty()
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
    pub fn remove(&mut self, id: &O::Key) -> Option<O> {
        let aabb = self.id_map.get(id)?.get_aabb();
        self.store.remove(&IndexNode {
            id: id.clone(),
            aabb,
        });
        self.id_map.remove(id)
    }
}

#[cfg(test)]
mod tests {
    use geo::Point;

    use crate::geo_obj::aabb_from_circle;

    use super::*;

    #[derive(Debug, Clone)]
    struct TestObj {
        id: u128,
        aabb: AABB<[f64; 3]>,
    }

    impl GeoObj for TestObj {
        type Key = u128;
        fn get_id(&self) -> &Self::Key {
            &self.id
        }
        fn get_aabb(&self) -> AABB<[f64; 3]> {
            self.aabb
        }
    }

    impl From<&TestObj> for TestObj {
        fn from(value: &TestObj) -> Self {
            TestObj {
                id: value.id,
                aabb: value.aabb,
            }
        }
    }

    fn circle(id: u128, lon: f64, lat: f64, radius: f64) -> TestObj {
        TestObj {
            id,
            aabb: aabb_from_circle(Point::new(lon, lat), radius, 0.0),
        }
    }

    #[test]
    fn insert_update_and_remove_keep_the_index_in_sync() {
        let mut store: Store<TestObj> = Store::new();
        let a = circle(1, 13.405, 52.52, 20.0);
        let b = circle(2, 13.4051, 52.52, 20.0);
        let b_aabb = b.aabb;

        store.insert(a);
        store.insert(b);
        let collisions = store.get_intersection_exluding_id(b_aabb, &2);
        assert_eq!(collisions.len(), 1);
        assert_eq!(collisions[0].id, 1);
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);

        // Move `b` far away. Its old tree entry must be gone.
        let b_moved = circle(2, 14.0, 53.0, 20.0);
        let b_moved_aabb = b_moved.aabb;
        store.update(b_moved);
        assert!(
            store
                .get_intersection_exluding_id(b_moved_aabb, &2)
                .is_empty()
        );
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);

        // A new entity at the new position collides with `b`, not its old
        // position.
        let c = circle(3, 14.0001, 53.0, 20.0);
        let c_aabb = c.aabb;
        store.insert(c);
        let collisions = store.get_intersection_exluding_id(c_aabb, &3);
        assert_eq!(collisions.len(), 1);
        assert_eq!(collisions[0].id, 2);

        let removed = store.remove(&1).unwrap();
        assert_eq!(removed.id, 1);
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);
    }

    #[test]
    #[allow(clippy::needless_borrows_for_generic_args)]
    fn insert_and_update_accept_borrowed_entities() {
        let mut store: Store<TestObj> = Store::new();
        let a = circle(1, 13.405, 52.52, 20.0);
        let b = circle(2, 13.4051, 52.52, 20.0);

        store.insert(&a);
        store.insert(&b);
        store.update(&a);
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);
    }

    #[test]
    fn inserting_an_existing_id_replaces_it() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 13.405, 52.52, 20.0));

        // Same ID, far away: replace the entry instead of adding a second one.
        let moved = circle(1, 14.0, 53.0, 20.0);
        let moved_aabb = moved.aabb;
        store.insert(moved);
        assert_eq!(store.len(), 1);
        assert_eq!(store.tree_len(), 1);
        assert_eq!(store.get(&1).unwrap().aabb, moved_aabb);
    }

    #[test]
    fn query_returns_envelope_candidates_without_exact_checks() {
        let radius = 100.0;
        let a = circle(1, 0.0, 0.0, radius);
        // About 150 m east and 150 m north of `a`: the envelopes overlap, but
        // the circles are about 212 m apart and do not.
        let offset_deg = 150.0 / 111_320.0;
        let b = circle(2, offset_deg, offset_deg, radius);
        let b_aabb = b.aabb;

        let mut store: Store<TestObj> = Store::new();
        store.insert(a);
        store.insert(b);

        let candidates = store.get_intersection_exluding_id(b_aabb, &2);
        assert_eq!(candidates.len(), 1);
        assert_eq!(candidates[0].id, 1);
    }

    #[test]
    fn from_entities_keeps_the_last_duplicate_id() {
        let objects = vec![
            circle(1, 13.405, 52.52, 20.0),
            circle(1, 14.0, 53.0, 20.0),
            circle(2, 14.0, 53.0, 20.0),
        ];

        let store: Store<TestObj> = Store::from_entities(&objects);
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);
        assert_eq!(store.get(&1).unwrap().aabb, objects[1].aabb);
    }

    #[test]
    fn query_filtered_returns_entities_intersecting_the_envelope() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 0.0, 0.0, 20.0));
        store.insert(circle(2, 0.0001, 0.0, 20.0));
        store.insert(circle(3, 1.0, 0.0, 20.0));

        let query = aabb_from_circle(Point::new(0.0, 0.0), 20.0, 0.0);
        let mut ids: Vec<u128> = store
            .query_filtered(query, |_| true)
            .iter()
            .map(|o| o.id)
            .collect();
        ids.sort_unstable();

        assert_eq!(ids, vec![1, 2]);
    }

    #[test]
    fn query_filtered_applies_the_filter_only_to_envelope_candidates() {
        use std::cell::RefCell;

        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 0.0, 0.0, 20.0));
        store.insert(circle(2, 0.0001, 0.0, 20.0));
        store.insert(circle(3, 1.0, 0.0, 20.0));

        let seen = RefCell::new(Vec::new());
        let query = aabb_from_circle(Point::new(0.0, 0.0), 20.0, 0.0);
        let results = store.query_filtered(query, |o| {
            seen.borrow_mut().push(o.id);
            o.id == 2
        });

        let mut seen = seen.into_inner();
        seen.sort_unstable();
        assert_eq!(seen, vec![1, 2]);
        assert_eq!(results.len(), 1);
        assert_eq!(results[0].id, 2);
    }

    #[test]
    fn query_filtered_returns_empty_when_no_envelope_intersects() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 0.0, 0.0, 20.0));

        let query = aabb_from_circle(Point::new(10.0, 10.0), 20.0, 0.0);
        assert!(store.query_filtered(query, |_| true).is_empty());
    }

    #[test]
    fn query_filtered_returns_empty_for_an_empty_store() {
        let store: Store<TestObj> = Store::new();
        let query = AABB::from_corners([0.0; 3], [1.0; 3]);

        assert!(store.query_filtered(query, |_| true).is_empty());
    }

    #[test]
    fn query_filtered_filter_can_capture_external_state() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 0.0, 0.0, 20.0));
        store.insert(circle(2, 0.0001, 0.0, 20.0));

        let excluded = 2;
        let query = aabb_from_circle(Point::new(0.0, 0.0), 20.0, 0.0);
        let results = store.query_filtered(query, |o| o.id != excluded);

        assert_eq!(results.len(), 1);
        assert_eq!(results[0].id, 1);
        assert!(store.query_filtered(query, |_| false).is_empty());
    }

    #[test]
    fn query_filtered_includes_touching_envelopes() {
        let store: Store<TestObj> = Store::from_entities([
            TestObj {
                id: 1,
                aabb: AABB::from_corners([0.0; 3], [1.0; 3]),
            },
            TestObj {
                id: 2,
                aabb: AABB::from_corners([1.0; 3], [2.0; 3]),
            },
            TestObj {
                id: 3,
                aabb: AABB::from_corners([1.001; 3], [2.0; 3]),
            },
        ]);

        let query = AABB::from_corners([0.0; 3], [1.0; 3]);
        let mut ids: Vec<u128> = store
            .query_filtered(query, |_| true)
            .iter()
            .map(|o| o.id)
            .collect();
        ids.sort_unstable();

        assert_eq!(ids, vec![1, 2]);
    }
}
