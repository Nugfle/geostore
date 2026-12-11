use std::hash::Hash;

use rstar::AABB;

/// An entity that can be stored in a [`Store`](crate::Store).
///
/// Implementors provide a unique key and a conservative axis-aligned bounding
/// box in ECEF coordinates. The bounding box must fully contain the entity's
/// geometry: false positives are allowed, false negatives are not.
pub trait GeoObj {
    /// The unique identifier of the entity.
    type Key: Eq + Hash + Clone;
    /// Returns a reference to the unique identifier of the entity.
    fn get_id(&self) -> &Self::Key;
    /// Returns a conservative axis-aligned bounding box in ECEF coordinates.
    fn get_aabb(&self) -> AABB<[f64; 3]>;
}
