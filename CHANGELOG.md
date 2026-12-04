# Changelog

All notable changes to this project are documented in this file.

## [0.2.0] - 2026-12-04

### Breaking changes

- `GeoObj` is now a trait implemented by stored entity types. It defines an
  associated `Key` type plus `get_id` and `get_aabb`; the built-in `GeoObj`
  struct, `Entity` trait, `Circle`, and `Geometry` types were removed.
- `Store` is now generic over the entity type (`Store<O> where O: GeoObj`)
  instead of a fixed UUID-keyed object.
- Exact collision detection was removed from the crate. `insert` and `update`
  return envelope candidates; callers decide which candidates actually
  intersect.

### Added

- `Store::query_filtered` for envelope queries with a caller-supplied filter.
- `Store::get` to look up an entity by ID.
- Public `aabb_from_circle` and `aabb_for_polygon` helpers for building
  conservative ECEF bounding boxes from WGS84 geometry.
- `Default` implementation for `Store`.

### Changed

- `insert` and `update` return references to stored entities instead of clones.
- `from_entities` accepts any `IntoIterator` and keeps the last entity for
  duplicate IDs.
- The ID map now uses `HashMap`, and the R-tree stores only IDs and envelopes.

## [0.1.0] - 2026-12-04

Initial release.

- Spatial store for moving entities backed by an R-tree.
- Collision detection for circles and polygons in WGS84 coordinates.
- Insert, update, remove and bulk-construction APIs.
