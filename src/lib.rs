#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]
#![warn(missing_docs)]

use hashbrown::HashMap;
use rstar::{RTree, RTreeObject, iterators::LocateInEnvelopeIntersecting};

pub use crate::geo_obj::GeoObj;
use crate::wgs84_to_ecef::Ecef;
pub use crate::wgs84_to_ecef::{aabb_for_polygon, aabb_from_circle};
pub use rstar::AABB;

mod geo_obj;
mod wgs84_to_ecef;

/// A lazy iterator over the entities whose envelopes intersect a query
/// envelope.
///
/// The iterator borrows the store; collected results are references into it.
pub struct QueryIter<'a, O>
where
    O: GeoObj,
{
    store: &'a HashMap<O::Key, (O, AABB<Ecef>)>,
    inner: LocateInEnvelopeIntersecting<'a, IndexNode<O::Key>>,
}

impl<'a, O> QueryIter<'a, O>
where
    O: GeoObj,
{
    fn new(
        store: &'a HashMap<O::Key, (O, AABB<Ecef>)>,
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
        for node in self.inner.by_ref() {
            if let Some((obj, _)) = self.store.get(&node.id) {
                return Some(obj);
            }
        }
        None
    }
}

/// An entry in the spatial index.
///
/// The R-tree only stores an entity's ID and envelope. The entity itself is
/// owned by the store's ID map and is never duplicated in the index.
#[derive(Debug, PartialEq, Clone, Copy)]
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

/// A spatial store for moving entities.
///
/// Entities are indexed in an R-tree by a conservative 3D envelope computed
/// from their WGS84 geometry. [`Store::query`] returns every stored entity
/// whose envelope intersects a query envelope.
///
/// These are candidates only: the store does not perform exact geometry
/// checks. Callers can filter the query iterator with their own geometry test.
///
/// The ID map owns every entity. The R-tree only stores each entity's ID and
/// envelope, which keeps the index small and avoids owning or borrowing the
/// map's values.
pub struct Store<O>
where
    O: GeoObj,
{
    store: RTree<IndexNode<O::Key>>,
    id_map: HashMap<O::Key, (O, AABB<Ecef>)>,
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
    /// Returns the entity with the given ID.
    pub fn get(&self, id: &O::Key) -> Option<&O> {
        self.id_map.get(id).map(|(o, _)| o)
    }

    /// Returns the number of stored entities.
    pub fn len(&self) -> usize {
        self.id_map.len()
    }

    /// Returns `true` if the store contains no entities.
    pub fn is_empty(&self) -> bool {
        self.id_map.is_empty()
    }

    /// Removes all entities from the store while keeping the allocated memory
    /// for reuse.
    pub fn clear(&mut self) {
        self.store = RTree::new();
        self.id_map.clear();
    }

    /// Returns the number of entries in the spatial index.
    ///
    /// This should always equal [`Store::len`]; a mismatch indicates a stale
    /// index entry.
    pub fn tree_len(&self) -> usize {
        self.store.size()
    }

    /// Returns a read-only iterator over the entities stored in the store.
    pub fn iter(&self) -> impl Iterator<Item = &O> {
        self.id_map.values().map(|(obj, _)| obj)
    }
}

impl<O> Store<O>
where
    O: GeoObj,
{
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
            let aabb = obj.get_aabb();
            id_map.insert(obj.get_id().clone(), (obj, aabb));
        });

        let nodes = id_map
            .values()
            .map(|(obj, aabb)| IndexNode {
                id: obj.get_id().clone(),
                aabb: *aabb,
            })
            .collect();

        Self {
            store: RTree::bulk_load(nodes),
            id_map,
        }
    }

    /// Inserts an entity, taking ownership of it.
    ///
    /// If an entity with the same ID is already stored, it is replaced as if
    /// by [`Store::update`], and the previous entity is returned. Otherwise
    /// returns `None`.
    ///
    /// To find envelope candidates around the new entity, query the store
    /// with [`Store::query`]. The results are candidates only; run an exact
    /// geometry check if one is needed.
    pub fn insert(&mut self, entity: O) -> Option<O> {
        let obj = entity;
        let id = obj.get_id();
        if self.id_map.contains_key(id) {
            return self.replace(obj);
        }

        let aabb = obj.get_aabb();
        self.store.insert(IndexNode {
            id: id.clone(),
            aabb,
        });
        self.id_map.insert(id.clone(), (obj, aabb)).map(|(o, _)| o)
    }

    /// Replaces the stored entity with the same ID, taking ownership of the
    /// new entity.
    ///
    /// Returns the previous entity. If no entity with this ID exists, the
    /// store is left unchanged and `None` is returned.
    ///
    /// To find envelope candidates around the new geometry, query the store
    /// with [`Store::query`]. The results are candidates only; run an exact
    /// geometry check if one is needed.
    pub fn update(&mut self, entity: O) -> Option<O> {
        self.replace(entity)
    }

    fn replace(&mut self, obj: O) -> Option<O> {
        let id = obj.get_id();
        let old_aabb = self.id_map.get(id).map(|(_, aabb)| aabb)?;

        self.store.remove(&IndexNode {
            id: id.clone(),
            aabb: *old_aabb,
        });

        let new_aabb = obj.get_aabb();
        self.store.insert(IndexNode {
            id: id.clone(),
            aabb: new_aabb,
        });
        self.id_map
            .insert(id.clone(), (obj, new_aabb))
            .map(|(o, _)| o)
    }

    /// Returns an iterator over the entities whose envelopes intersect `aabb`.
    ///
    /// `aabb` is in ECEF coordinates. The results are envelope candidates
    /// only; run an exact geometry check if one is needed.
    pub fn query<'a>(&'a self, aabb: AABB<Ecef>) -> QueryIter<'a, O> {
        QueryIter::new(
            &self.id_map,
            self.store.locate_in_envelope_intersecting(aabb),
        )
    }

    /// Removes the entity with the given ID and returns it.
    ///
    /// Returns `None` if no entity with this ID is stored.
    pub fn remove(&mut self, id: O::Key) -> Option<O> {
        let (_, aabb) = *self.id_map.get(&id)?;
        let old = self.id_map.remove(&id);
        self.store.remove(&IndexNode { id, aabb });
        old.map(|(o, _)| o)
    }
}

#[cfg(test)]
mod tests {
    use geo::Point;

    use crate::aabb_from_circle;

    use super::*;

    #[derive(Debug, Clone, Copy)]
    struct TestObj {
        id: u128,
        aabb: AABB<[f64; 3]>,
    }

    impl From<&TestObj> for TestObj {
        fn from(value: &TestObj) -> Self {
            *value
        }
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

    fn circle(id: u128, lon: f64, lat: f64, radius: f64) -> TestObj {
        TestObj {
            id,
            aabb: aabb_from_circle(Point::new(lon, lat), radius, 0.0),
        }
    }

    fn query_ids(store: &Store<TestObj>, aabb: AABB<[f64; 3]>) -> Vec<u128> {
        let mut ids: Vec<u128> = store.query(aabb).map(|obj| obj.id).collect();
        ids.sort_unstable();
        ids
    }

    #[test]
    fn insert_and_update_accept_owned_entities() {
        let mut store: Store<TestObj> = Store::new();
        let a = circle(1, 13.405, 52.52, 20.0);
        let b = circle(2, 13.4051, 52.52, 20.0);

        store.insert(a);
        store.insert(b);
        store.update(a);
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);
    }

    #[test]
    fn iter_returns_every_stored_entity() {
        let mut store: Store<TestObj> = Store::new();
        let entities = [
            circle(1, 13.405, 52.52, 20.0),
            circle(2, 13.4051, 52.52, 20.0),
            circle(3, 14.0, 53.0, 20.0),
        ];
        for entity in entities {
            store.insert(entity);
        }

        let mut ids: Vec<u128> = store.iter().map(|obj| obj.id).collect();
        ids.sort_unstable();
        assert_eq!(ids, [1, 2, 3]);
    }

    #[test]
    fn iter_on_an_empty_store_is_empty() {
        let store: Store<TestObj> = Store::new();

        assert_eq!(store.iter().count(), 0);
    }

    #[test]
    fn clear_removes_all_entities_and_allows_reuse() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 13.405, 52.52, 20.0));
        store.insert(circle(2, 13.4051, 52.52, 20.0));

        store.clear();

        assert!(store.is_empty());
        assert_eq!(store.len(), 0);
        assert_eq!(store.tree_len(), 0);
        assert_eq!(store.iter().count(), 0);
        assert_eq!(
            store
                .query(aabb_from_circle(Point::new(13.405, 52.52), 20.0, 0.0))
                .count(),
            0
        );

        store.insert(circle(3, 14.0, 53.0, 20.0));
        assert_eq!(store.len(), 1);
        assert_eq!(store.tree_len(), 1);
    }

    #[test]
    fn inserting_an_existing_id_replaces_it() {
        let mut store: Store<TestObj> = Store::new();
        let original = circle(1, 13.405, 52.52, 20.0);
        let original_aabb = original.aabb;
        assert!(store.insert(original).is_none());

        // Same ID, far away: replace the entry instead of adding a second one.
        let moved = circle(1, 14.0, 53.0, 20.0);
        let moved_aabb = moved.aabb;
        let replaced = store.insert(moved).expect("existing ID should be replaced");
        assert_eq!(replaced.id, 1);
        assert_eq!(replaced.aabb, original_aabb);
        assert_eq!(store.len(), 1);
        assert_eq!(store.tree_len(), 1);
        assert_eq!(store.get(&1).unwrap().aabb, moved_aabb);
    }

    #[test]
    fn update_on_an_unknown_id_leaves_the_store_unchanged() {
        let mut store: Store<TestObj> = Store::new();

        assert!(store.update(circle(1, 13.405, 52.52, 20.0)).is_none());
        assert!(store.is_empty());
        assert_eq!(store.tree_len(), 0);
    }

    #[test]
    fn insert_update_and_remove_keep_the_index_in_sync() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 13.405, 52.52, 20.0));
        store.insert(circle(2, 13.4051, 52.52, 20.0));
        assert_eq!(
            query_ids(&store, circle(0, 13.4051, 52.52, 20.0).aabb),
            [1, 2]
        );

        // Move `2` far away. Its old tree entry must be gone.
        let old_aabb = store.get(&2).unwrap().get_aabb();
        store.update(circle(2, 14.0, 53.0, 20.0));
        assert!(store.query(old_aabb).all(|obj| obj.id != 2));
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);

        // A new entity at the new position finds `2`, not its old position.
        let c = circle(3, 14.0001, 53.0, 20.0);
        let c_aabb = c.aabb;
        store.insert(c);
        assert_eq!(query_ids(&store, c_aabb), [2, 3]);

        let removed = store.remove(1).unwrap();
        assert_eq!(removed.id, 1);
        assert!(store.get(&1).is_none());
        assert_eq!(store.len(), 2);
        assert_eq!(store.tree_len(), 2);
    }

    #[test]
    fn query_returns_the_entities_whose_envelopes_intersect() {
        let mut store: Store<TestObj> = Store::new();
        store.insert(circle(1, 0.0, 0.0, 20.0));
        store.insert(circle(2, 0.0001, 0.0, 20.0));
        store.insert(circle(3, 1.0, 0.0, 20.0));

        let query = aabb_from_circle(Point::new(0.0, 0.0), 20.0, 0.0);
        assert_eq!(query_ids(&store, query), [1, 2]);
    }

    #[test]
    fn query_on_an_empty_store_is_empty() {
        let store: Store<TestObj> = Store::new();
        let query = AABB::from_corners([0.0; 3], [1.0; 3]);

        assert_eq!(store.query(query).count(), 0);
    }

    #[test]
    fn query_includes_touching_envelopes() {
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
        assert_eq!(query_ids(&store, query), [1, 2]);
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
}
