//! Query benchmarks across store sizes and entity densities.
//!
//! Usage:
//!     cargo bench --bench query
//!     cargo bench --bench query -- query/iter
//!     cargo bench --bench query -- query/collect
//!
//! Every population is generated on a jittered grid around Berlin in one of two
//! density regimes:
//!
//! * `sparse`: 100 m spacing, about 100 entities/km²
//! * `dense`:  10 m spacing, about 10 000 entities/km²
//!
//! A fixed 100 m radius query at the centre of the world returns a handful of
//! entities for sparse data and several hundred for dense data. This isolates
//! how query cost scales with population size and with local entity density.
//!
//! Every population is queried in three ways:
//!
//! * `iter`: consumes the lazy [`Store::query`] iterator without allocating a
//!   result vector.
//! * `collect`: collects the same iterator into a `Vec` (`query_unfiltered`).
//! * `filtered`: collects through `query_filtered` with a trivially-true
//!   filter, isolating the filter-passing overhead from the query itself.
//!
//! Every iteration performs exactly one query, so Criterion's throughput is
//! reported as queries per second.

use std::hint::black_box;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use geo::Point;
use geostore::{AABB, GeoObj, Store, aabb_from_circle};

/// Store populations to benchmark.
const SIZES: [usize; 4] = [100, 1_000, 100_000, 1_000_000];

/// Reference location used for all fixtures (Berlin).
const REF_LAT: f64 = 52.52;
const REF_LON: f64 = 13.405;
const METERS_PER_DEG_LAT: f64 = 111_320.0;

/// All entities are circles with this radius.
const ENTITY_RADIUS_M: f64 = 25.0;

/// The query envelope is a circle with this radius.
const QUERY_RADIUS_M: f64 = 100.0;

#[derive(Clone, Copy, Debug)]
enum Density {
    Sparse,
    Dense,
}

impl Density {
    const ALL: [Self; 2] = [Self::Sparse, Self::Dense];

    fn label(self) -> &'static str {
        match self {
            Density::Sparse => "sparse",
            Density::Dense => "dense",
        }
    }

    fn spacing_m(self) -> f64 {
        match self {
            Density::Sparse => 100.0,
            Density::Dense => 10.0,
        }
    }
}

#[derive(Clone, Debug)]
struct BenchEntity {
    id: u64,
    aabb: AABB<[f64; 3]>,
}

impl GeoObj for BenchEntity {
    type Key = u64;

    fn get_id(&self) -> &Self::Key {
        &self.id
    }

    fn get_aabb(&self) -> AABB<[f64; 3]> {
        self.aabb
    }
}

struct Fixture {
    store: Store<BenchEntity>,
    query: AABB<[f64; 3]>,
}

impl Fixture {
    fn new(n: usize, density: Density) -> Self {
        let spacing = density.spacing_m();
        let side = (n as f64).sqrt().ceil().max(1.0) as usize;
        let world_m = side as f64 * spacing;
        let meters_per_deg_lon = METERS_PER_DEG_LAT * REF_LAT.to_radians().cos();
        let mut rng = SplitMix64::new(0x9E37_79B9_7F4A_7C15 ^ n as u64);

        // Jitter avoids perfectly regular query boundaries. Both density
        // regimes use the same seed and jitter pattern for comparability.
        let jitter = spacing * 0.3;
        let entities = (0..n).map(|i| {
            let gx = i % side;
            let gy = i / side;
            let x = (gx as f64 + 0.5) * spacing + rng.symmetric(jitter) - world_m / 2.0;
            let y = (gy as f64 + 0.5) * spacing + rng.symmetric(jitter) - world_m / 2.0;
            let lon = REF_LON + x / meters_per_deg_lon;
            let lat = REF_LAT + y / METERS_PER_DEG_LAT;

            BenchEntity {
                id: i as u64,
                aabb: aabb_from_circle(Point::new(lon, lat), ENTITY_RADIUS_M, 0.0),
            }
        });

        Self {
            store: Store::from_entities(entities),
            query: aabb_from_circle(Point::new(REF_LON, REF_LAT), QUERY_RADIUS_M, 0.0),
        }
    }

    fn hits(&self) -> usize {
        self.store.query_unfiltered(self.query).len()
    }
}

fn bench_query(c: &mut Criterion) {
    let mut group = c.benchmark_group("query");

    // Each iteration issues one query, so one element per iteration makes
    // Criterion report throughput as queries per second.
    group.throughput(Throughput::Elements(1));

    for n in SIZES {
        for density in Density::ALL {
            let fixture = Fixture::new(n, density);
            check_fixture(&fixture, n, density);

            // Consume the lazy iterator without building a result vector. Each
            // item is forced through black_box so the ID-map lookup cannot be
            // optimized away when the entity is unused.
            let id = BenchmarkId::new(format!("iter/{}", density.label()), n);
            group.bench_with_input(id, &fixture, |b, fixture| {
                b.iter(|| {
                    let mut visited = 0usize;
                    for entity in fixture.store.query(black_box(fixture.query)) {
                        black_box(entity);
                        visited += 1;
                    }
                    black_box(visited)
                });
            });

            // Collect the same iterator. query_unfiltered is exactly
            // `query(...).collect::<Vec<_>>()`, so this includes allocation and
            // result-vector writes.
            let id = BenchmarkId::new(format!("collect/{}", density.label()), n);
            group.bench_with_input(id, &fixture, |b, fixture| {
                b.iter(|| black_box(fixture.store.query_unfiltered(black_box(fixture.query))));
            });

            // A trivially-true filter isolates the query and result-collection
            // overhead from any geometry check the caller might supply.
            let id = BenchmarkId::new(format!("filtered/{}", density.label()), n);
            group.bench_with_input(id, &fixture, |b, fixture| {
                b.iter(|| {
                    black_box(
                        fixture
                            .store
                            .query_filtered(black_box(fixture.query), |_| true),
                    )
                });
            });
        }
    }

    group.finish();
}

fn check_fixture(fixture: &Fixture, n: usize, density: Density) {
    assert_eq!(fixture.store.len(), n, "store lost entities (n = {n})");
    assert_eq!(
        fixture.store.tree_len(),
        n,
        "index size does not match population (n = {n})"
    );

    let hits = fixture.hits();
    match density {
        Density::Sparse => assert!(
            hits <= 30,
            "sparse query should only hit a few entities, got {hits} (n = {n})"
        ),
        Density::Dense => assert!(
            hits >= 50,
            "dense query should hit many entities, got {hits} (n = {n})"
        ),
    }
}

criterion_group!(benches, bench_query);
criterion_main!(benches);

/// Small deterministic PRNG so the benchmark does not need another dependency.
struct SplitMix64(u64);

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn symmetric(&mut self, amplitude: f64) -> f64 {
        (self.unit() * 2.0 - 1.0) * amplitude
    }
}
