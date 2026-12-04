//! Finds the largest number of entities that can all be updated within one
//! second, i.e. the largest population that can be kept at 1 Hz per entity.
//!
//! The search is exponential followed by a binary search. Every population is
//! built, warmed up, and then updated for a few consecutive ticks; the median
//! tick duration is compared against the one-second budget.
//!
//! Usage:
//!     cargo bench --bench update_throughput -- [options]
//!
//! Run with `--help` for the available options.

use std::env;
use std::hint::black_box;
use std::process;
use std::time::Instant;

use geo::{LineString, Point, Polygon};
use geostore::{Circle, Entity, Geometry, Store};
use uuid::Uuid;

/// Every entity is updated once per second.
const TICK_BUDGET: f64 = 1.0;

/// Entities are placed on a local tangent plane around this reference point.
const REF_LAT: f64 = 52.52;
const REF_LON: f64 = 13.405;
const METERS_PER_DEG_LAT: f64 = 111_320.0;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Shape {
    Circle,
    Polygon,
}

impl Shape {
    fn parse(value: &str) -> Self {
        match value {
            "circle" => Shape::Circle,
            "polygon" => Shape::Polygon,
            other => fatal(&format!(
                "unknown shape `{other}` (expected `circle` or `polygon`)"
            )),
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Shape::Circle => "circle",
            Shape::Polygon => "polygon",
        }
    }
}

struct Config {
    start: usize,
    max: usize,
    spacing_m: f64,
    radius_m: f64,
    speed_mps: f64,
    shape: Shape,
    samples: usize,
    tolerance_pct: f64,
    meters_per_deg_lon: f64,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            start: 1_000,
            max: 2_000_000,
            spacing_m: 100.0,
            radius_m: 25.0,
            speed_mps: 10.0,
            shape: Shape::Circle,
            samples: 3,
            tolerance_pct: 2.0,
            meters_per_deg_lon: METERS_PER_DEG_LAT * REF_LAT.to_radians().cos(),
        }
    }
}

impl Config {
    fn parse() -> Self {
        let mut cfg = Self::default();
        let args: Vec<String> = env::args().skip(1).collect();
        let mut i = 0;

        while i < args.len() {
            let flag = args[i].as_str();
            let mut value = |name: &str| -> String {
                i += 1;
                match args.get(i) {
                    Some(value) => value.clone(),
                    None => fatal(&format!("missing value for `{name}`")),
                }
            };

            match flag {
                "-h" | "--help" => {
                    print_help();
                    process::exit(0);
                }
                // Passed automatically by `cargo bench` for custom harnesses.
                "--bench" => {}
                "--start" => cfg.start = parse_usize(&value(flag), flag),
                "--max" => cfg.max = parse_usize(&value(flag), flag),
                "--spacing" => cfg.spacing_m = parse_f64(&value(flag), flag),
                "--radius" => cfg.radius_m = parse_f64(&value(flag), flag),
                "--speed" => cfg.speed_mps = parse_f64(&value(flag), flag),
                "--shape" => cfg.shape = Shape::parse(&value(flag)),
                "--samples" => cfg.samples = parse_usize(&value(flag), flag),
                "--tolerance" => cfg.tolerance_pct = parse_f64(&value(flag), flag),
                other => fatal(&format!("unknown option `{other}` (try --help)")),
            }
            i += 1;
        }

        if cfg.start == 0 {
            fatal("--start must be greater than zero");
        }
        if cfg.max == 0 {
            fatal("--max must be greater than zero");
        }
        if cfg.start > cfg.max {
            cfg.start = cfg.max;
        }
        if cfg.spacing_m <= 0.0 {
            fatal("--spacing must be greater than zero");
        }
        if cfg.radius_m <= 0.0 {
            fatal("--radius must be greater than zero");
        }
        if cfg.speed_mps < 0.0 {
            fatal("--speed must not be negative");
        }
        if cfg.samples == 0 {
            fatal("--samples must be greater than zero");
        }
        if cfg.tolerance_pct <= 0.0 {
            fatal("--tolerance must be greater than zero");
        }

        cfg
    }
}

struct EntityState {
    id: Uuid,
    base_x_m: f64,
    base_y_m: f64,
    dir_x: f64,
    dir_y: f64,
}

impl EntityState {
    /// Position of this entity at the given tick. Movement wraps around the
    /// world so the entity density stays constant for the whole measurement.
    fn entity(&self, tick: u64, world_m: f64, cfg: &Config) -> BenchEntity {
        let travelled = cfg.speed_mps * tick as f64;
        let x = (self.base_x_m + self.dir_x * travelled).rem_euclid(world_m);
        let y = (self.base_y_m + self.dir_y * travelled).rem_euclid(world_m);

        BenchEntity {
            id: self.id,
            lon: REF_LON + x / cfg.meters_per_deg_lon,
            lat: REF_LAT + y / METERS_PER_DEG_LAT,
            radius_m: cfg.radius_m,
            meters_per_deg_lon: cfg.meters_per_deg_lon,
            shape: cfg.shape,
        }
    }
}

struct BenchEntity {
    id: Uuid,
    lon: f64,
    lat: f64,
    radius_m: f64,
    meters_per_deg_lon: f64,
    shape: Shape,
}

impl Entity for BenchEntity {
    fn get_id(&self) -> Uuid {
        self.id
    }

    fn get_geometry(&self) -> Geometry {
        match self.shape {
            Shape::Circle => {
                Geometry::Circle(Circle::new(Point::new(self.lon, self.lat), self.radius_m))
            }
            Shape::Polygon => {
                let dlat = self.radius_m / METERS_PER_DEG_LAT;
                let dlon = self.radius_m / self.meters_per_deg_lon;
                let exterior = LineString::from(vec![
                    (self.lon - dlon, self.lat - dlat),
                    (self.lon + dlon, self.lat - dlat),
                    (self.lon + dlon, self.lat + dlat),
                    (self.lon - dlon, self.lat + dlat),
                    (self.lon - dlon, self.lat - dlat),
                ]);
                Geometry::Polygon(Polygon::new(exterior, Vec::new()))
            }
        }
    }

    fn get_altitude(&self) -> f64 {
        0.0
    }
}

struct World {
    store: Store<BenchEntity>,
    states: Vec<EntityState>,
    world_m: f64,
}

impl World {
    fn build(n: usize, cfg: &Config) -> Self {
        // A jittered grid keeps the density predictable. The world grows with
        // the population so every probed size is measured at the same density.
        let side = (n as f64).sqrt().ceil().max(1.0) as usize;
        let world_m = side as f64 * cfg.spacing_m;
        let mut rng = SplitMix64::new(0x9E37_79B9_7F4A_7C15 ^ n as u64);

        let jitter = cfg.spacing_m * 0.30;
        let states: Vec<EntityState> = (0..n)
            .map(|i| {
                let gx = i % side;
                let gy = i / side;
                let angle = rng.unit() * std::f64::consts::TAU;

                EntityState {
                    id: Uuid::from_u128(i as u128),
                    base_x_m: ((gx as f64 + 0.5) * cfg.spacing_m + rng.symmetric(jitter))
                        .rem_euclid(world_m),
                    base_y_m: ((gy as f64 + 0.5) * cfg.spacing_m + rng.symmetric(jitter))
                        .rem_euclid(world_m),
                    dir_x: angle.cos(),
                    dir_y: angle.sin(),
                }
            })
            .collect();

        let entities = states
            .iter()
            .map(|state| state.entity(0, world_m, cfg))
            .collect();

        Self {
            store: Store::from_entities(entities),
            states,
            world_m,
        }
    }
}

#[derive(Clone)]
struct Measurement {
    n: usize,
    tick_s: f64,
    per_entity_us: f64,
    updates_per_s: f64,
}

impl Measurement {
    fn from_samples(n: usize, mut samples: Vec<f64>) -> Self {
        samples.sort_by(f64::total_cmp);
        let tick_s = samples[samples.len() / 2];
        Self {
            n,
            tick_s,
            per_entity_us: tick_s * 1e6 / n as f64,
            updates_per_s: n as f64 / tick_s,
        }
    }
}

fn update_tick(world: &mut World, cfg: &Config, tick: u64) -> f64 {
    let start = Instant::now();
    for state in &world.states {
        let entity = state.entity(tick, world.world_m, cfg);
        black_box(world.store.update(entity));
    }
    start.elapsed().as_secs_f64()
}

fn measure(n: usize, cfg: &Config, tick: &mut u64) -> Measurement {
    let mut world = World::build(n, cfg);

    // Warm up: initializes the rayon pool, caches, and lets the r-tree settle
    // after the bulk load. Not included in the measurement.
    update_tick(&mut world, cfg, *tick);
    *tick += 1;

    let mut samples = Vec::with_capacity(cfg.samples);
    for sample in 0..cfg.samples {
        let elapsed = update_tick(&mut world, cfg, *tick);
        *tick += 1;
        samples.push(elapsed);

        // Clearly over budget already; no need to measure more ticks.
        if sample == 0 && elapsed > TICK_BUDGET * 5.0 {
            break;
        }
    }

    assert_eq!(
        world.store.len(),
        n,
        "store lost entities while updating (n = {n})"
    );
    assert_eq!(
        world.store.tree_len(),
        n,
        "stale r-tree entries after updating (n = {n})"
    );

    Measurement::from_samples(n, samples)
}

fn main() {
    let cfg = Config::parse();
    print_header(&cfg);

    let mut tick = 0u64;
    let mut best: Option<Measurement> = None;
    let mut first_failing: Option<Measurement> = None;

    // Phase 1: find a feasible population (shrinking from --start if needed).
    let mut probe = cfg.start;
    while probe > 1 {
        let measurement = measure(probe, &cfg, &mut tick);
        print_row(&measurement);

        if measurement.tick_s <= TICK_BUDGET {
            best = Some(measurement);
            break;
        }

        first_failing = Some(measurement);
        probe /= 2;
    }

    if best.is_none() {
        let measurement = measure(1, &cfg, &mut tick);
        print_row(&measurement);
        if measurement.tick_s <= TICK_BUDGET {
            best = Some(measurement);
        } else {
            first_failing = Some(measurement);
        }
    }

    // Phase 2: grow exponentially until the first population that misses the
    // budget (or until --max is reached).
    if let Some(mut current) = best.clone()
        && first_failing.is_none()
    {
        while current.n < cfg.max {
            let next = current.n.saturating_mul(2).min(cfg.max);
            let measurement = measure(next, &cfg, &mut tick);
            print_row(&measurement);

            if measurement.tick_s <= TICK_BUDGET {
                current = measurement.clone();
                best = Some(measurement);
            } else {
                first_failing = Some(measurement);
                break;
            }
        }
    }

    // Phase 3: binary search between the best feasible and the first failing
    // population, down to the requested relative tolerance.
    if let (Some(mut best), Some(failing)) = (best, first_failing.clone()) {
        let mut lo = best.n;
        let mut hi = failing.n;

        loop {
            let tolerance = ((lo as f64) * cfg.tolerance_pct / 100.0).max(1.0);
            if (hi - lo) as f64 <= tolerance {
                break;
            }

            let mid = lo + (hi - lo) / 2;
            if mid == lo {
                break;
            }

            let measurement = measure(mid, &cfg, &mut tick);
            print_row(&measurement);

            if measurement.tick_s <= TICK_BUDGET {
                lo = mid;
                best = measurement;
            } else {
                hi = mid;
                first_failing = Some(measurement);
            }
        }

        println!();
        println!(
            "Maximum sustainable population at 1 Hz: {} entities",
            format_count(best.n)
        );
        println!(
            "  tick: {:.3} s | per entity: {:.2} \u{b5}s | {:.0} updates/s | headroom: {:.1}%",
            best.tick_s,
            best.per_entity_us,
            best.updates_per_s,
            (1.0 - best.tick_s / TICK_BUDGET) * 100.0
        );

        if best.n < cfg.max
            && let Some(failing) = &first_failing
        {
            println!(
                "  first failing population: {} entities ({:.3} s/tick)",
                format_count(failing.n),
                failing.tick_s
            );
        }
        if best.n == cfg.max {
            println!(
                "  note: --max ({}) was reached; the real limit may be higher",
                format_count(cfg.max)
            );
        }
    } else {
        println!();
        println!(
            "All probed populations up to --max ({}) fit within 1 s; raise --max to find the limit.",
            format_count(cfg.max)
        );
    }
}

fn print_header(cfg: &Config) {
    let density = 1_000_000.0 / (cfg.spacing_m * cfg.spacing_m);
    let threads = rayon::current_num_threads();

    println!("geo-store update throughput benchmark");
    println!("  target:        every entity updated once per second (1 Hz)");
    println!(
        "  shape:         {}{}",
        cfg.shape.as_str(),
        match cfg.shape {
            Shape::Circle => format!(" (radius {:.1} m)", cfg.radius_m),
            Shape::Polygon => format!(" (half-size {:.1} m)", cfg.radius_m),
        }
    );
    println!(
        "  density:       {density:.1} entities/km\u{b2} (spacing {:.1} m)",
        cfg.spacing_m
    );
    println!("  movement:      {:.1} m/s", cfg.speed_mps);
    println!(
        "  sampling:      {} tick(s) per population, median reported",
        cfg.samples
    );
    println!(
        "  search:        exponential + binary search, {:.1}% tolerance",
        cfg.tolerance_pct
    );
    println!("  rayon threads: {threads}");
    println!();
    println!(
        "{:>12}  {:>12}  {:>16}  {:>14}",
        "entities", "tick [ms]", "per entity [µs]", "updates/s"
    );
    println!("{}", "-".repeat(62));
}

fn print_row(m: &Measurement) {
    println!(
        "{:>12}  {:>12.3}  {:>16.3}  {:>14.0}",
        format_count(m.n),
        m.tick_s * 1e3,
        m.per_entity_us,
        m.updates_per_s
    );
}

fn format_count(value: usize) -> String {
    let digits = value.to_string();
    let mut out = String::with_capacity(digits.len() + digits.len() / 3);
    for (i, ch) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push('\u{202f}');
        }
        out.push(ch);
    }
    out
}

fn parse_usize(value: &str, flag: &str) -> usize {
    value
        .parse()
        .unwrap_or_else(|_| fatal(&format!("invalid number for `{flag}`: `{value}`")))
}

fn parse_f64(value: &str, flag: &str) -> f64 {
    value
        .parse()
        .unwrap_or_else(|_| fatal(&format!("invalid number for `{flag}`: `{value}`")))
}

fn fatal(message: &str) -> ! {
    eprintln!("error: {message}");
    process::exit(2);
}

fn print_help() {
    println!(
        "\
Usage: cargo bench --bench update_throughput -- [options]

Finds the largest entity population that can be fully updated within one
second (1 Hz per entity).

Options:
  --start <N>       first population to probe              [default: 1000]
  --max <N>         upper bound for the search             [default: 2000000]
  --spacing <M>     average distance between entities, m   [default: 100]
  --radius <M>      circle radius / polygon half-size, m   [default: 25]
  --speed <MPS>     entity movement per tick, m/s          [default: 10]
  --shape <SHAPE>   circle or polygon                      [default: circle]
  --samples <N>     measured ticks per population          [default: 3]
  --tolerance <PCT> relative search tolerance, percent     [default: 2]
  -h, --help        print this help

Examples:
  cargo bench --bench update_throughput
  cargo bench --bench update_throughput -- --shape polygon --spacing 50
  cargo bench --bench update_throughput -- --radius 100 --spacing 200 --speed 0"
    );
}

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
