# geostore

[![Crates.io](https://img.shields.io/crates/v/geostore.svg)](https://crates.io/crates/geostore)
[![Documentation](https://docs.rs/geostore/badge.svg)](https://docs.rs/geostore)

A small spatial store for moving geographic entities with collision detection.
Entities provide a circle or polygon in WGS84 longitude/latitude coordinates;
the store indexes them in an R-tree and reports collisions on insert and update.
Entities can be removed by ID.

## Usage

Add the crate and its coordinate dependencies to your `Cargo.toml`:

```toml
[dependencies]
geostore = "0.1"
geo = "0.34"
uuid = { version = "1", features = ["v4"] }
```

Then implement `Entity` for your type:

```rust
use geo::Point;
use geostore::{Circle, Entity, Geometry, Store};
use uuid::Uuid;

#[derive(Clone)]
struct Vehicle {
    id: Uuid,
    lon: f64,
    lat: f64,
}

impl Entity for Vehicle {
    fn get_id(&self) -> Uuid {
        self.id
    }

    fn get_geometry(&self) -> Geometry {
        Geometry::Circle(Circle::new(Point::new(self.lon, self.lat), 25.0))
    }

    fn get_altitude(&self) -> f64 {
        0.0 // metres above the WGS84 ellipsoid
    }
}

fn main() {
    let mut store = Store::new();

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

    // The first insert cannot collide with anything yet.
    assert!(store.insert(car.clone()).is_empty());

    // Inserting the truck returns the car it overlaps.
    let collisions = store.insert(truck);
    assert_eq!(collisions.len(), 1);

    // Move the car and update it by id.
    car.lon = 13.50;
    assert!(store.update(car.clone()).is_empty());

    // Remove by id; the stored object is returned.
    assert!(store.remove(car.id).is_some());
}
```

`Store::insert` and `Store::update` return every stored entity that collides
with the inserted or moved entity. Use `GeoObj::id` and `GeoObj::geometry` to
inspect the results.

For polygons, use `Geometry::Polygon(Polygon)`; polygon coordinates are also
interpreted as longitude/latitude. Use `Store::from_entities` to build a store
from an existing collection in one go. Entity IDs must be unique.

## Minimum supported Rust version

Rust 1.90 or newer.

## License

Licensed under the [MIT License](https://opensource.org/license/mit). See the
`LICENSE` file for details.
