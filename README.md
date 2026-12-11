# geostore

[![Crates.io](https://img.shields.io/crates/v/geostore.svg)](https://crates.io/crates/geostore)
[![Documentation](https://docs.rs/geostore/badge.svg)](https://docs.rs/geostore)

A small spatial store for moving geographic entities. Entities provide a
conservative bounding box derived from their WGS84 geometry; the store indexes
those boxes in an R-tree and finds envelope candidates on query. Entities can be
removed by ID.

## Usage

Add the crate and its coordinate dependencies to your `Cargo.toml`:

```toml
[dependencies]
geostore = "0.4"
geo = "0.34"
uuid = { version = "1", features = ["v4"] }
```

Then implement `GeoObj` for your entity. The bounding-box helpers convert
WGS84 longitude/latitude and altitude to a conservative ECEF box:

```rust
use geo::Point;
use geostore::{AABB, GeoObj, Store, aabb_from_circle};
use uuid::Uuid;

#[derive(Clone, Debug)]
struct Vehicle {
    id: Uuid,
    lon: f64,
    lat: f64,
}

impl GeoObj for Vehicle {
    type Key = Uuid;

    fn get_id(&self) -> &Self::Key {
        &self.id
    }

    fn get_aabb(&self) -> AABB<[f64; 3]> {
        aabb_from_circle(Point::new(self.lon, self.lat), 25.0, 0.0)
    }
}

fn main() {
    let mut store: Store<Vehicle> = Store::new();

    let mut car = Vehicle {
        id: Uuid::new_v4(),
        lon: 13.405,
        lat: 52.52,
    };
    let truck = Vehicle {
        id: Uuid::new_v4(),
        lon: 13.4051,
        lat: 52.52,
    };
    let truck_id = truck.id;
    let truck_aabb = truck.get_aabb();

    // Insert the car and truck. `insert_or_replace` takes ownership of the
    // entity.
    store.insert_or_replace(car.clone());
    store.insert_or_replace(truck);

    // The car's envelope intersects the truck's, so the car is an envelope
    // candidate. The store does not run exact geometry checks.
    let candidates: Vec<_> = store
        .query(truck_aabb)
        .filter(|o| o.id != truck_id)
        .collect();
    assert_eq!(candidates.len(), 1);
    assert_eq!(candidates[0].id, car.id);

    // Move the car and update it by id. `insert_or_replace` also takes
    // ownership and returns the previous entity.
    car.lon = 13.50;
    let replaced = store
        .insert_or_replace(car)
        .expect("the car is stored");
    assert_eq!(replaced.lon, 13.405);

    // Remove by id; the stored object is returned.
    assert!(store.remove(replaced.id).is_some());
}
```

`Store::insert_or_replace` inserts a new entity or replaces the stored entity
with the same ID. It takes ownership of the entity and returns the entity it
replaced, if any (`None` for a new ID). To find candidates, query the store
with an envelope: `Store::query` returns a lazy iterator over every stored
entity whose envelope intersects it. These are candidates only: the store does
not run exact geometry checks. Filter the iterator with your own geometry
logic.

Use `Store::get` to look up an entity by ID, and `Store::iter` to iterate over
all stored entities. `Store::len`, `Store::is_empty`, and `Store::tree_len`
report the store and index sizes, while `Store::clear` removes every entity
from the store.

For polygons, use `aabb_for_polygon`; polygon coordinates are also interpreted
as longitude/latitude. Use `Store::from_entities` to build a store from an
iterator of entities in one bulk load. If the input contains duplicate IDs, the
last entity for each ID is kept.

The ID map owns the entities. The R-tree stores only each entity's ID and
envelope and resolves entities through the map, so the index holds no second
copy of any geometry.

## Minimum supported Rust version

Rust 1.90 or newer.

## License

Licensed under the [MIT License](https://opensource.org/license/mit). See the
`LICENSE` file for details.
