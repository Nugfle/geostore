//! Micro benchmarks for the conservative AABB helpers.
//!
//! Usage:
//!     cargo bench --bench aabb
//!     cargo bench --bench aabb -- aabb_for_polygon
//!
//! Polygon benchmarks are parameterized by the number of ring vertices.
//! Throughput is reported per vertex so the linear scaling of the conversion
//! and curvature-margin passes is visible.

use std::f64::consts::TAU;
use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use geo::{Coord, LineString, Point, Polygon};
use geostore::{aabb_for_polygon, aabb_from_circle};

/// Reference location used for all fixtures (Berlin).
const REF_LAT: f64 = 52.52;
const REF_LON: f64 = 13.405;

/// Polygons approximate circles of this radius on the local tangent plane.
const POLYGON_RADIUS_M: f64 = 100.0;

const METERS_PER_DEG_LAT: f64 = 111_320.0;

/// Builds a closed, regular ring around the reference location.
fn local_ring(vertices: usize, radius_m: f64) -> LineString {
    assert!(vertices >= 3, "a ring needs at least three vertices");

    let dlat = radius_m / METERS_PER_DEG_LAT;
    let dlon = radius_m / (METERS_PER_DEG_LAT * REF_LAT.to_radians().cos());

    let mut coords: Vec<Coord<f64>> = (0..vertices)
        .map(|i| {
            let angle = TAU * i as f64 / vertices as f64;
            Coord {
                x: REF_LON + dlon * angle.cos(),
                y: REF_LAT + dlat * angle.sin(),
            }
        })
        .collect();
    // Rings are expected to be closed; include the closing edge explicitly so
    // the benchmark exercises the same geometry a caller would supply.
    coords.push(coords[0]);

    LineString::new(coords)
}

fn bench_circle(c: &mut Criterion) {
    let position = Point::new(REF_LON, REF_LAT);

    c.bench_function("aabb_from_circle", |b| {
        b.iter(|| aabb_from_circle(black_box(position), black_box(25.0), black_box(0.0)));
    });
}

fn bench_polygon(c: &mut Criterion) {
    let mut group = c.benchmark_group("aabb_for_polygon");

    for vertices in [4usize, 16, 64, 256, 1024] {
        let polygon = Polygon::new(local_ring(vertices, POLYGON_RADIUS_M), Vec::new());

        // Everything includes the repeated closing vertex.
        group.throughput(Throughput::Elements((vertices + 1) as u64));
        group.bench_with_input(
            BenchmarkId::from_parameter(vertices),
            &polygon,
            |b, polygon| {
                b.iter(|| aabb_for_polygon(black_box(polygon), black_box(0.0)));
            },
        );
    }

    group.finish();
}

fn bench_polygon_with_hole(c: &mut Criterion) {
    let exterior = local_ring(64, POLYGON_RADIUS_M);
    let hole = local_ring(32, POLYGON_RADIUS_M / 2.0);
    let polygon = Polygon::new(exterior, vec![hole]);

    let mut group = c.benchmark_group("aabb_for_polygon_with_hole");
    group.throughput(Throughput::Elements((64 + 1 + 32 + 1) as u64));
    group.bench_function("exterior_64_hole_32", |b| {
        b.iter(|| aabb_for_polygon(black_box(&polygon), black_box(0.0)));
    });
    group.finish();
}

criterion_group!(
    benches,
    bench_circle,
    bench_polygon,
    bench_polygon_with_hole
);
criterion_main!(benches);
