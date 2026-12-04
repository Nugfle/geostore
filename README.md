# geostore

[![Crates.io](https://img.shields.io/crates/v/geostore.svg)](https://crates.io/crates/geostore)
[![Documentation](https://docs.rs/geostore/badge.svg)](https://docs.rs/geostore)

A small spatial store for moving geographic entities. Entities provide a
circle or polygon in WGS84 longitude/latitude coordinates; the store indexes
them in an R-tree and returns envelope candidates on insert and update.
Entities can be removed by ID.

## Usage

Add the crate and its coordinate dependencies to your `Cargo.toml`:

```toml
[dependencies]
geostore = "0.1"
geo = "0.34"
uuid = { version = "1", features = ["v4"] }
```

Then implement `From<&YourType>` for `GeoObj`, using the ID type as the
generic parameter:

```rust
use geo::Point;
use geostore::{Circle, GeoObj, Store};
use uuid::Uuid;

struct Vehicle {
    id: Uuid,
    lon: f64,
    lat: f64,
}

impl From<&Vehicle> for GeoObj<Uuid> {
    fn from(vehicle: &Vehicle) -> Self {
        GeoObj::from_circle(
            vehicle.id,
            Circle::new(Point::new(vehicle.lon, vehicle.lat), 25.0),
            0.0, // metres above the WGS84 ellipsoid
        )
    }
}

fn main() {
    let mut store: Store<Uuid> = Store::new();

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

    // The first insert cannot have any candidates yet.
    assert!(store.insert(&car).is_empty());

    // Inserting the truck returns the car as an envelope candidate.
    let candidates = store.insert(&truck);
    assert_eq!(candidates.len(), 1);

    // The store does not run exact collision checks; the caller decides.
    let truck_obj: GeoObj<Uuid> = (&truck).into();
    let collisions: Vec<_> = candidates
        .into_iter()
        .filter(|other| truck_obj.geometry.check_collision(&other.geometry))
        .collect();
    assert_eq!(collisions.len(), 1);

    // Move the car and update it by id.
    car.lon = 13.50;
    assert!(store.update(&car).is_empty());

    // Remove by id; the stored object is returned.
    assert!(store.remove(car.id).is_some());
}
```

`Store::insert` and `Store::update` return every stored entity whose envelope
intersects the inserted or moved entity's envelope. These are candidates only:
apply `Geometry::check_collision` to decide which ones actually collide. Use
`GeoObj::id` and `GeoObj::geometry` to inspect the results.

For polygons, use `GeoObj::from_polygon`; polygon coordinates are also
interpreted as longitude/latitude. Use `Store::from_entities` to build a store
from a slice of entities in one bulk load. Entity IDs must be unique; inserting
an existing ID replaces the stored entity.

The ID map owns the entities. The R-tree stores only each entity's ID and
envelope and resolves entities through the map, so the index holds no second
copy of any geometry.

## Minimum supported Rust version

Rust 1.90 or newer.

## License

Licensed under the [MIT License](https://opensource.org/license/mit). See the
`LICENSE` file for details.
