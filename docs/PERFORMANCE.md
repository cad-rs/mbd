# Performance

How fast this crate solves, measured on one machine against MuJoCo and
Project Chrono on the same systems. The commercial tools this crate is
benchmarked against (Adams, SolidWorks Motion, Inventor, RecurDyn) are not
installed here and are not measured: nothing below says how they compare.

- **Machine**: Intel Core i7-13700 (8 performance and 8 efficient cores),
  32 GB, Windows 11; every engine on one thread.
- **Versions**: this crate after 0.18.0 (the changes listed under
  "Unreleased" in the changelog; rustc 1.99.1, release build), MuJoCo
  4.0.1 (Python bindings, stepping in C with `nstep`), Chrono 10.0.0
  (PyChrono, one Python call a step).
- **Pinned**: this crate and MuJoCo run pinned to the performance cores
  at high priority. Left to the scheduler, a long run here often lands on
  an efficient core and takes two to three times as long, and the same
  run varies by that much from one try to the next. Pinned, repeated runs
  agree to about 10 %.
- **Chrono** was measured before that, unpinned, and has not been run
  again. Its times may be up to two or three times what a pinned run
  would take, so every comparison with it below likely overstates this
  crate's lead.
- **Times**: wall time of the stepping alone (the model built outside the
  clock). This crate and MuJoCo take the least of three runs or more,
  except runs over about 0.7 s, which run once; Chrono the least of three
  (two for the chains).
- **Reproduce** (on Windows, pinned by `start /b /wait /high /affinity
  5555 …`; on Linux, by `taskset`):

  ```sh
  cargo run --release --example bench -- precision <dir>
  cargo run --release --example bench -- chains <dir>
  cargo run --release --example bench -- agent
  <mujoco env>/python -I tests/tier_c/bench_mujoco.py <dir>
  <chrono env>/python -I tests/tier_c/bench_chrono.py <dir>
  ```

## Accuracy against cost

The five Tier C cases (`tests/tier_c/cases.rs`) that all three engines
run:
- a double pendulum;
- a spatial chain (a ball joint and two hinges);
- a tumbling free body;
- a cart pendulum with a stiff damper;
- a four-bar, whose loop MuJoCo closes with a soft equality.

Each engine runs every case at several settings:
- this crate at error tolerances 1e-4 to 1e-10, by HHT-α and by
  Dormand–Prince;
- MuJoCo at fixed steps of 10 ms to 0.1 ms, by RK4 and by its default
  semi-implicit Euler;
- Chrono at fixed steps of 1 ms to 50 µs, by its index-3 HHT. It uses the
  Tier C runner's scene and direct sparse QR solver. Its Newton tolerance
  is loosened from 1e-10 to 1e-6, which leaves the errors unchanged and
  makes the small steps up to seven times cheaper.

Each case runs for 1 to 3 simulated seconds. The error is the largest
distance of a body origin from a reference over the output times (every
10 ms). The reference is this crate's Dormand–Prince at 1e-12; MuJoCo's
RK4 at 0.1 ms agrees with it to 1.3e-12 m on the double pendulum and
6.8e-13 m on the tumbler.

Comparing engines at one fixed setting says little, because their errors
at that setting differ by orders of magnitude. What matters is **the cost
of reaching a given accuracy**. The tables below give, for each engine,
its cheapest run whose error is within the bound: the wall time in
milliseconds, with the setting. Chrono's are unpinned (see above).

**Error ≤ 1e-6 m**

| case | multibody Dormand–Prince | multibody HHT-α | MuJoCo RK4 | Chrono HHT (unpinned) |
|---|---|---|---|---|
| double pendulum | 27 (tol 1e-4) | 318 (tol 1e-10) | 2.0 (dt 5 ms) | 305 (dt 0.2 ms) |
| spatial chain | 65 (tol 1e-8) | not reached | 1.5 (dt 5 ms) | 1849 (dt 0.1 ms) |
| tumbler | 10 (tol 1e-4) | 96 (tol 1e-10) | 1.5 (dt 10 ms) | 61 (dt 1 ms) |
| cart pendulum | 60 (tol 1e-10) | 416 (tol 1e-10) | 102 (dt 0.1 ms) | 1773 (dt 0.1 ms) |
| four-bar | 21 (tol 1e-6) | 298 (tol 1e-10) | 8.7 (dt 1 ms) | 668 (dt 0.2 ms) |

**Error ≤ 1e-8 m**

| case | multibody Dormand–Prince | MuJoCo RK4 |
|---|---|---|
| double pendulum | 27 (tol 1e-4) | 4.3 (dt 2 ms) |
| spatial chain | 129 (tol 1e-10) | 7.3 (dt 1 ms) |
| tumbler | 10 (tol 1e-4) | 2.7 (dt 5 ms) |
| cart pendulum | 60 (tol 1e-10) | not reached (1.8e-7 at 0.1 ms) |
| four-bar | 29 (tol 1e-8) | 86 (dt 0.1 ms) |

Neither HHT reaches 1e-8 on any case within its settings: this crate's
best is 9.8e-8, Chrono's 1.2e-8. MuJoCo's default Euler does not reach
1e-6 on any case: its errors at 0.1 ms range from 4.7e-5 m (the cart
pendulum) to 1.4e-2 m (the spatial chain).

What the tables show:
- **Small open trees**: MuJoCo's RK4 is 4 to 43 times faster than this
  crate's Dormand–Prince at equal accuracy. Its step costs 4 to 9 µs,
  against 31 to 204 µs here, where every stage rebuilds the problem,
  factors the constraint saddle and projects onto the constraints.
- **The closed loop and the stiff damper**:
  - On the four-bar, MuJoCo's RK4 is 2.4 times faster at 1e-6, but at
    1e-8 this crate's Dormand–Prince is three times faster.
  - On the cart pendulum, this crate's Dormand–Prince is 1.7 times
    faster at 1e-6, and MuJoCo's RK4 does not get to 1e-8.
- **Chrono's HHT** (unpinned): this crate's Dormand–Prince reaches 1e-6
  6 to 32 times sooner. Its HHT-α ranges from 1.6 times slower than
  Chrono's (the tumbler) to 4.3 times faster (the cart pendulum).
- **HHT-α's tolerance is per step**: its `error_tol` bounds each step's
  local error estimate. The error over the run is 8 to 25 000 times the
  tolerance, the more so the tighter it is (on the double pendulum: tol
  1e-4 gives 8.4e-4 m, tol 1e-10 gives 1.5e-7 m). Dormand–Prince
  ([`simulate_runge_kutta`](INTEGRATING.md)) stays within 7 times its
  tolerance on four of the cases, and within 180 times on the stiff cart
  pendulum. Use it for accuracy on smooth motion; HHT-α is for
  robustness (contact, stiff elements, events).

<details>
<summary>All runs: this crate (pinned)</summary>

| case | engine | setting | error (m) | wall (ms) | steps |
|---|---|---|---|---|---|
| double_pendulum | multibody HHT-α | tol 1e-4 | 8.4e-4 | 19.33 | 276 |
| double_pendulum | multibody HHT-α | tol 1e-6 | 5.9e-5 | 28.37 | 983 |
| double_pendulum | multibody HHT-α | tol 1e-8 | 2.9e-6 | 76.81 | 4381 |
| double_pendulum | multibody HHT-α | tol 1e-10 | 1.5e-7 | 317.95 | 20086 |
| double_pendulum | multibody Dormand–Prince | tol 1e-4 | 1.0e-8 | 26.67 | 202 |
| double_pendulum | multibody Dormand–Prince | tol 1e-6 | 1.0e-8 | 27.30 | 202 |
| double_pendulum | multibody Dormand–Prince | tol 1e-8 | 5.1e-9 | 31.69 | 237 |
| double_pendulum | multibody Dormand–Prince | tol 1e-10 | 7.6e-11 | 49.82 | 499 |
| spatial_chain | multibody HHT-α | tol 1e-4 | 1.7e-2 | 41.87 | 324 |
| spatial_chain | multibody HHT-α | tol 1e-6 | 9.6e-4 | 65.39 | 1371 |
| spatial_chain | multibody HHT-α | tol 1e-8 | 5.0e-5 | 146.63 | 6238 |
| spatial_chain | multibody HHT-α | tol 1e-10 | 2.5e-6 | 559.12 | 28354 |
| spatial_chain | multibody Dormand–Prince | tol 1e-4 | 3.0e-6 | 34.70 | 152 |
| spatial_chain | multibody Dormand–Prince | tol 1e-6 | 2.9e-6 | 36.33 | 157 |
| spatial_chain | multibody Dormand–Prince | tol 1e-8 | 4.4e-8 | 64.94 | 310 |
| spatial_chain | multibody Dormand–Prince | tol 1e-10 | 7.0e-10 | 128.94 | 633 |
| tumbler | multibody HHT-α | tol 1e-4 | 1.1e-3 | 5.64 | 304 |
| tumbler | multibody HHT-α | tol 1e-6 | 6.9e-5 | 8.61 | 1201 |
| tumbler | multibody HHT-α | tol 1e-8 | 3.1e-6 | 24.59 | 5516 |
| tumbler | multibody HHT-α | tol 1e-10 | 1.5e-7 | 96.35 | 24535 |
| tumbler | multibody Dormand–Prince | tol 1e-4 | 9.2e-10 | 10.39 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-6 | 9.2e-10 | 10.48 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-8 | 9.2e-10 | 10.74 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-10 | 2.5e-11 | 18.43 | 601 |
| cart_pendulum | multibody HHT-α | tol 1e-4 | 8.8e-4 | 16.23 | 360 |
| cart_pendulum | multibody HHT-α | tol 1e-6 | 3.8e-5 | 30.38 | 1278 |
| cart_pendulum | multibody HHT-α | tol 1e-8 | 1.7e-6 | 92.29 | 5561 |
| cart_pendulum | multibody HHT-α | tol 1e-10 | 9.8e-8 | 416.33 | 25539 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-4 | 3.1e-4 | 22.03 | 204 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-6 | 6.3e-5 | 21.98 | 207 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-8 | 1.8e-6 | 32.69 | 327 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-10 | 6.9e-9 | 60.20 | 630 |
| four_bar | multibody HHT-α | tol 1e-4 | 4.6e-3 | 21.57 | 179 |
| four_bar | multibody HHT-α | tol 1e-6 | 1.2e-4 | 28.35 | 635 |
| four_bar | multibody HHT-α | tol 1e-8 | 6.2e-6 | 73.61 | 2821 |
| four_bar | multibody HHT-α | tol 1e-10 | 4.5e-7 | 298.41 | 13324 |
| four_bar | multibody Dormand–Prince | tol 1e-4 | 2.5e-7 | 21.45 | 102 |
| four_bar | multibody Dormand–Prince | tol 1e-6 | 2.5e-7 | 20.51 | 102 |
| four_bar | multibody Dormand–Prince | tol 1e-8 | 1.3e-9 | 29.49 | 147 |
| four_bar | multibody Dormand–Prince | tol 1e-10 | 8.8e-11 | 54.55 | 302 |

</details>

<details>
<summary>All runs: MuJoCo (pinned)</summary>

| case | engine | setting | error (m) | wall (ms) | steps |
|---|---|---|---|---|---|
| double_pendulum | MuJoCo RK4 | dt 0.01 | 1.1e-06 | 1.09 | 200 |
| double_pendulum | MuJoCo RK4 | dt 0.005 | 7.7e-08 | 2.03 | 400 |
| double_pendulum | MuJoCo RK4 | dt 0.002 | 2.1e-09 | 4.28 | 1000 |
| double_pendulum | MuJoCo RK4 | dt 0.001 | 1.3e-10 | 9.04 | 2000 |
| double_pendulum | MuJoCo RK4 | dt 0.0005 | 9.2e-12 | 15.99 | 4000 |
| double_pendulum | MuJoCo RK4 | dt 0.0002 | 1.4e-12 | 38.67 | 10000 |
| double_pendulum | MuJoCo RK4 | dt 0.0001 | 1.3e-12 | 78.16 | 20000 |
| double_pendulum | MuJoCo Euler | dt 0.01 | 1.5e-02 | 0.34 | 200 |
| double_pendulum | MuJoCo Euler | dt 0.005 | 7.7e-03 | 0.54 | 400 |
| double_pendulum | MuJoCo Euler | dt 0.002 | 3.1e-03 | 1.10 | 1000 |
| double_pendulum | MuJoCo Euler | dt 0.001 | 1.5e-03 | 2.09 | 2000 |
| double_pendulum | MuJoCo Euler | dt 0.0005 | 7.7e-04 | 3.96 | 4000 |
| double_pendulum | MuJoCo Euler | dt 0.0002 | 3.1e-04 | 9.93 | 10000 |
| double_pendulum | MuJoCo Euler | dt 0.0001 | 1.5e-04 | 20.16 | 20000 |
| spatial_chain | MuJoCo RK4 | dt 0.01 | 1.4e-05 | 0.85 | 150 |
| spatial_chain | MuJoCo RK4 | dt 0.005 | 8.2e-07 | 1.51 | 300 |
| spatial_chain | MuJoCo RK4 | dt 0.002 | 2.1e-08 | 3.52 | 750 |
| spatial_chain | MuJoCo RK4 | dt 0.001 | 1.3e-09 | 7.32 | 1500 |
| spatial_chain | MuJoCo RK4 | dt 0.0005 | 8.0e-11 | 14.04 | 3000 |
| spatial_chain | MuJoCo RK4 | dt 0.0002 | 9.2e-12 | 38.83 | 7500 |
| spatial_chain | MuJoCo RK4 | dt 0.0001 | 8.5e-12 | 72.47 | 15000 |
| spatial_chain | MuJoCo Euler | dt 0.01 | 8.9e-01 | 0.29 | 150 |
| spatial_chain | MuJoCo Euler | dt 0.005 | 3.0e-01 | 0.47 | 300 |
| spatial_chain | MuJoCo Euler | dt 0.002 | 7.5e-02 | 1.01 | 750 |
| spatial_chain | MuJoCo Euler | dt 0.001 | 5.2e-02 | 1.95 | 1500 |
| spatial_chain | MuJoCo Euler | dt 0.0005 | 5.8e-02 | 3.77 | 3000 |
| spatial_chain | MuJoCo Euler | dt 0.0002 | 2.8e-02 | 9.75 | 7500 |
| spatial_chain | MuJoCo Euler | dt 0.0001 | 1.4e-02 | 19.28 | 15000 |
| tumbler | MuJoCo RK4 | dt 0.01 | 7.3e-08 | 1.48 | 300 |
| tumbler | MuJoCo RK4 | dt 0.005 | 4.5e-09 | 2.72 | 600 |
| tumbler | MuJoCo RK4 | dt 0.002 | 1.2e-10 | 6.51 | 1500 |
| tumbler | MuJoCo RK4 | dt 0.001 | 7.6e-12 | 13.59 | 3000 |
| tumbler | MuJoCo RK4 | dt 0.0005 | 1.1e-12 | 26.99 | 6000 |
| tumbler | MuJoCo RK4 | dt 0.0002 | 7.0e-13 | 66.07 | 15000 |
| tumbler | MuJoCo RK4 | dt 0.0001 | 6.8e-13 | 136.51 | 30000 |
| tumbler | MuJoCo Euler | dt 0.01 | 6.1e-02 | 0.69 | 300 |
| tumbler | MuJoCo Euler | dt 0.005 | 3.0e-02 | 1.05 | 600 |
| tumbler | MuJoCo Euler | dt 0.002 | 1.2e-02 | 2.34 | 1500 |
| tumbler | MuJoCo Euler | dt 0.001 | 6.0e-03 | 4.24 | 3000 |
| tumbler | MuJoCo Euler | dt 0.0005 | 3.0e-03 | 8.17 | 6000 |
| tumbler | MuJoCo Euler | dt 0.0002 | 1.2e-03 | 20.29 | 15000 |
| tumbler | MuJoCo Euler | dt 0.0001 | 5.9e-04 | 40.38 | 30000 |
| cart_pendulum | MuJoCo RK4 | dt 0.01 | 3.0e-04 | 1.22 | 200 |
| cart_pendulum | MuJoCo RK4 | dt 0.005 | 4.7e-04 | 2.26 | 400 |
| cart_pendulum | MuJoCo RK4 | dt 0.002 | 1.3e-04 | 5.32 | 1000 |
| cart_pendulum | MuJoCo RK4 | dt 0.001 | 2.7e-05 | 9.72 | 2000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0005 | 3.8e-06 | 20.20 | 4000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0002 | 2.5e-06 | 49.48 | 10000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0001 | 1.8e-07 | 102.03 | 20000 |
| cart_pendulum | MuJoCo Euler | dt 0.01 | 4.8e-03 | 0.47 | 200 |
| cart_pendulum | MuJoCo Euler | dt 0.005 | 2.4e-03 | 0.74 | 400 |
| cart_pendulum | MuJoCo Euler | dt 0.002 | 9.4e-04 | 1.76 | 1000 |
| cart_pendulum | MuJoCo Euler | dt 0.001 | 4.7e-04 | 3.13 | 2000 |
| cart_pendulum | MuJoCo Euler | dt 0.0005 | 2.5e-04 | 5.55 | 4000 |
| cart_pendulum | MuJoCo Euler | dt 0.0002 | 9.4e-05 | 14.27 | 10000 |
| cart_pendulum | MuJoCo Euler | dt 0.0001 | 4.7e-05 | 27.45 | 20000 |
| four_bar | MuJoCo RK4 | dt 0.01 | 2.0e-05 | 0.78 | 100 |
| four_bar | MuJoCo RK4 | dt 0.005 | 1.1e-05 | 1.77 | 200 |
| four_bar | MuJoCo RK4 | dt 0.002 | 2.4e-06 | 4.40 | 500 |
| four_bar | MuJoCo RK4 | dt 0.001 | 6.5e-07 | 8.72 | 1000 |
| four_bar | MuJoCo RK4 | dt 0.0005 | 1.7e-07 | 17.40 | 2000 |
| four_bar | MuJoCo RK4 | dt 0.0002 | 1.8e-08 | 42.08 | 5000 |
| four_bar | MuJoCo RK4 | dt 0.0001 | 1.1e-09 | 85.70 | 10000 |
| four_bar | MuJoCo Euler | dt 0.01 | 7.8e-03 | 0.32 | 100 |
| four_bar | MuJoCo Euler | dt 0.005 | 1.4e-02 | 0.55 | 200 |
| four_bar | MuJoCo Euler | dt 0.002 | 7.4e-03 | 1.05 | 500 |
| four_bar | MuJoCo Euler | dt 0.001 | 3.9e-03 | 2.16 | 1000 |
| four_bar | MuJoCo Euler | dt 0.0005 | 2.0e-03 | 4.29 | 2000 |
| four_bar | MuJoCo Euler | dt 0.0002 | 8.3e-04 | 11.20 | 5000 |
| four_bar | MuJoCo Euler | dt 0.0001 | 4.1e-04 | 21.85 | 10000 |

</details>

<details>
<summary>All runs: Chrono (unpinned)</summary>

| case | engine | setting | error (m) | wall (ms) | steps |
|---|---|---|---|---|---|
| double_pendulum | Chrono HHT | dt 0.001 | 7.1e-06 | 65.4 | 2000 |
| double_pendulum | Chrono HHT | dt 0.0005 | 1.8e-06 | 125.6 | 4000 |
| double_pendulum | Chrono HHT | dt 0.0002 | 2.9e-07 | 305.0 | 10000 |
| double_pendulum | Chrono HHT | dt 0.0001 | 7.3e-08 | 586.4 | 20000 |
| double_pendulum | Chrono HHT | dt 5e-05 | 1.8e-08 | 3037.1 | 40000 |
| spatial_chain | Chrono HHT | dt 0.001 | 3.0e-05 | 207.2 | 1500 |
| spatial_chain | Chrono HHT | dt 0.0005 | 1.1e-05 | 383.8 | 3000 |
| spatial_chain | Chrono HHT | dt 0.0002 | 2.0e-06 | 786.2 | 7500 |
| spatial_chain | Chrono HHT | dt 0.0001 | 5.3e-07 | 1848.6 | 15000 |
| spatial_chain | Chrono HHT | dt 5e-05 | 1.4e-07 | 3283.7 | 30000 |
| tumbler | Chrono HHT | dt 0.001 | 6.9e-07 | 61.0 | 3000 |
| tumbler | Chrono HHT | dt 0.0005 | 1.7e-07 | 95.8 | 6000 |
| tumbler | Chrono HHT | dt 0.0002 | 2.8e-08 | 244.7 | 15000 |
| tumbler | Chrono HHT | dt 0.0001 | 1.2e-08 | 621.9 | 30000 |
| tumbler | Chrono HHT | dt 5e-05 | 2.8e-08 | 990.5 | 60000 |
| cart_pendulum | Chrono HHT | dt 0.001 | 2.7e-04 | 161.1 | 2000 |
| cart_pendulum | Chrono HHT | dt 0.0005 | 8.6e-05 | 403.7 | 4000 |
| cart_pendulum | Chrono HHT | dt 0.0002 | 9.5e-06 | 822.8 | 10000 |
| cart_pendulum | Chrono HHT | dt 0.0001 | 4.3e-07 | 1773.4 | 20000 |
| cart_pendulum | Chrono HHT | dt 5e-05 | 3.4e-08 | 3173.6 | 40000 |
| four_bar | Chrono HHT | dt 0.001 | 2.4e-05 | 152.3 | 1000 |
| four_bar | Chrono HHT | dt 0.0005 | 6.1e-06 | 308.8 | 2000 |
| four_bar | Chrono HHT | dt 0.0002 | 9.7e-07 | 667.6 | 5000 |
| four_bar | Chrono HHT | dt 0.0001 | 2.4e-07 | 1334.9 | 10000 |
| four_bar | Chrono HHT | dt 5e-05 | 6.1e-08 | 2747.8 | 20000 |

</details>

## Large models

The model is a chain of N links, each 0.2 m long, hanging from a grounded
pivot. Each link is hinged about world Z to the one above, and the chain
is released from a 0.5 rad tilt; each run covers one simulated second.

These runs are not matched for accuracy (there is no reference at these
sizes). They show how the cost grows with the model:
- this crate's HHT-α at error tolerances 1e-6 and 1e-8;
- MuJoCo at a fixed 0.1 ms;
- Chrono's HHT at a fixed 50 µs (the Tier C runner's step).

Wall time for one simulated second, in seconds:

| links | multibody HHT-α, tol 1e-6 | multibody HHT-α, tol 1e-8 | MuJoCo RK4 | MuJoCo Euler | Chrono HHT (unpinned) |
|---|---|---|---|---|---|
| 10 | 0.09 | 0.21 | 0.09 | 0.02 | 14.4 |
| 50 | 0.50 | 1.25 | 0.60 | 0.15 | 816 |
| 100 | 0.87 | 2.70 | 2.16 | 0.55 | not run |
| 200 | 2.36 | 5.96 | 12.0 | 3.0 | not run |

Notes on the table:
- **Chrono** solves each step with the runner's direct sparse QR, which
  suits its small references but not large models. Its other solvers were
  not tried, so these Chrono figures say nothing about Chrono on large
  models in general. At 50 links one simulated second took 14 minutes, so
  100 and 200 links were not run.
- **MuJoCo** works in joint coordinates. A chain's mass matrix is full, so
  its step grows faster than the link count: 9 µs at 10 links, 1.2 ms at
  200.
- **This crate**: a Newton iteration takes about 15 µs at 10 links and
  0.29 ms at 200. At 10 links that is six times one of MuJoCo's RK4
  evaluations; at 200, about the same.

<details>
<summary>This crate's chain runs: steps, Newton iterations, iteration-matrix rebuilds</summary>

| links | engine | setting | wall for 1 s (ms) | steps | per step (µs) | Newton iterations | Jacobians |
|---|---|---|---|---|---|---|---|
| 10 | multibody HHT-α | tol 1e-6 | 93.5 | 730 | 128.1 | 3434 | 91 |
| 10 | multibody HHT-α | tol 1e-8 | 210.9 | 3283 | 64.3 | 14120 | 48 |
| 50 | multibody HHT-α | tol 1e-6 | 499.8 | 805 | 620.8 | 3617 | 94 |
| 50 | multibody HHT-α | tol 1e-8 | 1250.8 | 3789 | 330.1 | 16707 | 33 |
| 100 | multibody HHT-α | tol 1e-6 | 866.6 | 899 | 963.9 | 4007 | 80 |
| 100 | multibody HHT-α | tol 1e-8 | 2702.5 | 4291 | 629.8 | 20260 | 7 |
| 200 | multibody HHT-α | tol 1e-6 | 2356.6 | 1099 | 2144.3 | 5096 | 42 |
| 200 | multibody HHT-α | tol 1e-8 | 5956.9 | 4495 | 1325.2 | 20235 | 3 |

</details>

### What the first measurements found, and what changed

Measured before the changes below, two things made large models slower
than they needed to be. Both are now fixed.

**The constraint Jacobian.** Every Newton iteration rebuilds `J` at the
trial pose, which took most of a residual evaluation: 834 of 960 µs at
200 links, measured unpinned. It placed each joint's two marker frames
afresh for every unit motion of each of its bodies, twelve times over. It
now places them once and moves them along each motion. The jets are the
same to the bit, and building `J` takes about 2.7 times less.

**Subnormal numbers.** A planar chain's out-of-plane rounding (about
1e-17) decays step after step under HHT-α's damping. HHT-α's Newton
corrections carried it down to where products of two such values fall
into subnormal arithmetic:
- On the efficient cores, which run subnormals many times slower, a
  200-link run took three to four times as long. Flushing the subnormals
  to zero in the processor gave the same speed-up with the same steps
  and iterations, which pinned the cause down.
- On the performance cores the difference does not show.

HHT-α now sets correction entries below 1e-100 to zero; nothing physical
is that small, in any unit. The products then never come near the
subnormal range, whichever core runs it.

The same runs, pinned, before and after these two changes (seconds for
one simulated second; steps, Newton iterations and rebuilds unchanged):

| links | tolerance | before | after |
|---|---|---|---|
| 10 | 1e-8 | 0.39 | 0.24 |
| 50 | 1e-8 | 3.17 | 1.56 |
| 100 | 1e-8 | 7.26 | 3.37 |
| 200 | 1e-6 | 6.13 | 3.13 |
| 200 | 1e-8 | 15.3 | 7.47 |

The small cases above gained too, by up to 1.8 times for HHT-α (the
four-bar at 1e-10). Their errors and steps are unchanged.

## One call, as an agent makes it

One call each on Tier C's four-bar (gravity, four revolutes, one of them
closing the loop), as an agent's tool would make it (pinned):

| call on the four-bar | wall (ms) |
|---|---|
| position_ic (assemble) | 0.069 |
| static_equilibrium | 1.150 |
| reactions at it | 0.044 |
| modal_analysis | 1.327 |
| linear_plant | 1.318 |
| its frequency response at 100 frequencies | 0.027 |
| simulate 1 s (HHT-α, tol 1e-6, 101 frames) | 27.303 |
| a modal study as JSON in and out | 2.507 |
| kinematic_sweep, crank driven, 101 frames | 3.897 |

## What it means

- **An agent's calls on a mechanism of this size**, tens of bodies, come
  back fast:
  - assembly, statics, reactions, modes, a linear plant, its frequency
    response and a kinematic sweep each take 0.03 to 4 ms;
  - a simulation of 1 to 3 s of motion takes 10 to 300 ms, depending on
    the integrator and the accuracy asked for.

  A model's turn takes seconds, so the solver is not what an agent waits
  on.
- **At equal accuracy**:
  - MuJoCo is 4 to 43 times faster on small open trees.
  - This crate's Dormand–Prince is three times faster on the closed
    four-bar at 1e-8, and reaches accuracies on the stiff case that
    MuJoCo's RK4 does not.
  - Chrono's HHT (unpinned) is 6 to 32 times slower than this crate's
    Dormand–Prince.
  - MuJoCo's default Euler does not reach 1e-6 on any case.
- **Pick the integrator for the job**:
  - Dormand–Prince for accurate smooth motion.
  - HHT-α for contact, stiff elements and events. Its tolerance is a
    per-step target, not the error of the run.
- **Hundreds of bodies**: one simulated second of a 200-link chain takes
  2.4 to 6 s, so it is usable for batch work. A Newton iteration there
  costs about one MuJoCo evaluation.
- **Where the rest goes**: on small models, the fixed cost of each
  evaluation, six times MuJoCo's at ten links. Dormand–Prince rebuilds
  the problem, factors the saddle and projects at every stage.
