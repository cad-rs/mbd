//! Scaling benchmark (performance channel, roadmap §3 "Costs"): an N-link
//! pendulum chain of revolutes under gravity, timed for the dynamic IC, one
//! simulated second, the last frame's reactions and the static equilibrium
//! it hangs in.
//!
//! ```text
//! cargo run --release --example scaling -- [N ...]
//! ```

#[path = "common/chain.rs"]
mod chain;

use std::time::Instant;

use chain::chain;
use multibody::*;

fn main() {
    let sizes: Vec<usize> = std::env::args()
        .skip(1)
        .map(|a| a.parse().expect("body count"))
        .collect();
    let sizes = if sizes.is_empty() {
        vec![10, 25, 50, 100]
    } else {
        sizes
    };
    println!("bodies  ic[ms]  simulate 1 s[ms]  steps  newton  matrices  energy drift  reactions[ms]  static[ms]");
    for n in sizes {
        let sys = chain(n);
        let t0 = Instant::now();
        let ic = dynamic_ic(&sys, 0.0).unwrap();
        let ic_ms = t0.elapsed().as_secs_f64() * 1e3;
        let times: Vec<f64> = (0..=20).map(|k| k as f64 * 0.05).collect();
        let t1 = Instant::now();
        let sim = simulate(&sys, &times, &HhtSettings::default()).unwrap();
        let sim_ms = t1.elapsed().as_secs_f64() * 1e3;
        let e0 = energy(&sys, &ic.state, &ic.velocity).unwrap().total();
        let last = sim.frames.last().unwrap();
        let e1 = energy(&sys, &last.state, &last.velocity).unwrap().total();
        let t2 = Instant::now();
        last.reactions(&sys).unwrap();
        let reactions_ms = t2.elapsed().as_secs_f64() * 1e3;
        let t2 = Instant::now();
        static_equilibrium(&sys, 0.0, None).unwrap();
        let static_ms = t2.elapsed().as_secs_f64() * 1e3;
        println!(
            "{n:6}  {ic_ms:6.1}  {sim_ms:16.1}  {:5}  {:6}  {:8}  {:12.2e}  {reactions_ms:13.1}  {static_ms:10.1}",
            sim.stats.steps,
            sim.stats.newton_iterations,
            sim.stats.jacobians,
            ((e1 - e0) / e0).abs()
        );
    }
}
