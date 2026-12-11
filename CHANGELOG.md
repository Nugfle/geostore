# Changelog

All notable changes to this project are documented in this file.

## [0.4.0] - 2026-12-11

### Breaking changes

- `Store::query` now returns a lazy `QueryIter` instead of a `Vec<&O>`.
  `Store::query_iter` was removed; use `Store::query` and collect the iterator
  if an owned result vector is needed.
- `Store::query_filtered` was removed. Filter the `Store::query` iterator with
  your own predicate instead.
- `GeoObj` no longer requires `Clone + Debug`.

### Added

- Criterion benchmarks for bounding-box construction (`aabb`) and envelope
  queries (`query`), including lazy iteration across population sizes.

### Changed

- `aabb_for_polygon` builds the envelope in one pass over the exterior ring
  without allocating an intermediate `Vec`; holes cannot expand the bounds.
- The ID map now uses `hashbrown::HashMap`.
- `Store::query` resolves each hit directly through the ID map.

### Fixed

- `aabb_from_circle` and `aabb_for_polygon` now interpret `Point` x/y as
  longitude/latitude instead of passing latitude and longitude to the ECEF
  conversion in the wrong order.
- `aabb_for_polygon` returns a valid fallback envelope for empty polygons
  instead of relying on a non-empty caller precondition.

## [0.3.0] - 2026-12-07

### Breaking changes

- `Store::insert` and `Store::update` no longer return envelope candidates.
  Both now return `Option<O>`: the entity that was replaced, or `None`. To
  find candidates, query the store with the entity's envelope using
  `Store::query` or `Store::query_iter`.
- `Store::update` on an ID that is not stored leaves the store unchanged and
  returns `None`.

### Added

- `Store::query(aabb)` returns the entities whose envelopes intersect `aabb`.
- `Store::query_iter(aabb)` returns the same entities as a lazy `QueryIter`
  that borrows the store and allocates nothing until collected.
- `query_throughput` benchmark (`cargo bench --bench query_throughput`) that
  measures envelope query cost by population and query size.

### Changed

- `aabb_for_polygon` computes the envelope in a single pass over the vertices
  without allocating an intermediate `Vec`. Results are unchanged.
- The README example and the `insert` / `update` docs describe the new query
  pattern.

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
