# Performance

How fast this crate solves, measured on one machine against MuJoCo and
Project Chrono on the same systems. The commercial tools this crate is
benchmarked against (Adams, SolidWorks Motion, Inventor, RecurDyn) are not
installed here and are not measured: nothing below says how they compare.

- **Machine**: Intel Core i7-13700 (8 performance and 8 efficient cores),
  32 GB, Windows 11; every engine on one thread.
- **Versions**: this crate 0.18.0 (rustc 1.99.1, release build), MuJoCo
  4.0.1 (Python bindings, stepping in C with `nstep`), Chrono 10.0.0
  (PyChrono, one Python call a step).
- **Times**: wall time of the stepping alone (the model built outside the
  clock). This crate and MuJoCo take the least of three runs or more,
  except runs over about 0.7 s, which run once; Chrono the least of three
  (two for the chains). This crate and MuJoCo were measured in one
  session, Chrono in an earlier one the same day.
- **Noise**: on this machine the same run varies by up to about ±50 %
  between sessions (a hybrid processor and other load). Differences under
  a factor of two are not significant.
- **Reproduce**:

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
6.7e-13 m on the tumbler.

Comparing engines at one fixed setting says little, because their errors
at that setting differ by orders of magnitude. What matters is **the cost
of reaching a given accuracy**. The tables below give, for each engine,
its cheapest run whose error is within the bound: the wall time in
milliseconds, with the setting.

**Error ≤ 1e-6 m**

| case | multibody Dormand–Prince | multibody HHT-α | MuJoCo RK4 | Chrono HHT |
|---|---|---|---|---|
| double pendulum | 50 (tol 1e-6) | 427 (tol 1e-10) | 1.8 (dt 5 ms) | 305 (dt 0.2 ms) |
| spatial chain | 149 (tol 1e-8) | not reached | 1.7 (dt 5 ms) | 1849 (dt 0.1 ms) |
| tumbler | 20 (tol 1e-4) | 202 (tol 1e-10) | 1.6 (dt 10 ms) | 61 (dt 1 ms) |
| cart pendulum | 132 (tol 1e-10) | 1412 (tol 1e-10) | 163 (dt 0.1 ms) | 1773 (dt 0.1 ms) |
| four-bar | 49 (tol 1e-6) | 1677 (tol 1e-10) | 15 (dt 1 ms) | 668 (dt 0.2 ms) |

**Error ≤ 1e-8 m**

| case | multibody Dormand–Prince | MuJoCo RK4 |
|---|---|---|
| double pendulum | 50 (tol 1e-6) | 4.4 (dt 2 ms) |
| spatial chain | 306 (tol 1e-10) | 7.7 (dt 1 ms) |
| tumbler | 20 (tol 1e-4) | 2.9 (dt 5 ms) |
| cart pendulum | 132 (tol 1e-10) | not reached (1.8e-7 at 0.1 ms) |
| four-bar | 72 (tol 1e-8) | 190 (dt 0.1 ms) |

Neither HHT reaches 1e-8 on any case within its settings: this crate's
best is 9.8e-8, Chrono's 1.2e-8. MuJoCo's default Euler does not reach
1e-6 on any case: its errors at 0.1 ms range from 4.7e-5 m (the cart
pendulum) to 1.4e-2 m (the spatial chain).

What the tables show:
- **Small open trees**: MuJoCo's RK4 is 7 to 88 times faster than this
  crate's Dormand–Prince at equal accuracy. Its step costs 4 to 19 µs,
  against 55 to 480 µs here, where every stage rebuilds the problem,
  factors the constraint saddle and projects onto the constraints.
- **The closed loop and the stiff damper**: MuJoCo's RK4 is three times
  faster on the four-bar at 1e-6, but at 1e-8 this crate's Dormand–Prince
  is 2.6 times faster there, and MuJoCo's RK4 does not get to 1e-8 on
  the cart pendulum.
- **Chrono's HHT**: this crate's Dormand–Prince reaches 1e-6 3 to 14
  times sooner. Its HHT-α is in the same range as Chrono's: from 1.3
  times faster (the cart pendulum) to 3.3 times slower (the tumbler).
- **HHT-α's tolerance is per step**: its `error_tol` bounds each step's
  local error estimate. The error over the run is 8 to 25 000 times the
  tolerance, the more so the tighter it is (on the double pendulum: tol
  1e-4 gives 8.4e-4 m, tol 1e-10 gives 1.5e-7 m). Dormand–Prince
  ([`simulate_runge_kutta`](INTEGRATING.md)) stays within 7 times its
  tolerance on four of the cases, and within 180 times on the stiff cart
  pendulum. Use it for accuracy on smooth motion; HHT-α is for
  robustness (contact, stiff elements, events).

<details>
<summary>All runs: this crate</summary>

| case | engine | setting | error (m) | wall (ms) | steps |
|---|---|---|---|---|---|
| double_pendulum | multibody HHT-α | tol 1e-4 | 8.4e-4 | 22.84 | 276 |
| double_pendulum | multibody HHT-α | tol 1e-6 | 5.9e-5 | 33.45 | 983 |
| double_pendulum | multibody HHT-α | tol 1e-8 | 2.9e-6 | 98.94 | 4381 |
| double_pendulum | multibody HHT-α | tol 1e-10 | 1.5e-7 | 426.91 | 20086 |
| double_pendulum | multibody Dormand–Prince | tol 1e-4 | 1.0e-8 | 56.89 | 202 |
| double_pendulum | multibody Dormand–Prince | tol 1e-6 | 1.0e-8 | 49.71 | 202 |
| double_pendulum | multibody Dormand–Prince | tol 1e-8 | 5.1e-9 | 59.41 | 237 |
| double_pendulum | multibody Dormand–Prince | tol 1e-10 | 7.6e-11 | 108.97 | 499 |
| spatial_chain | multibody HHT-α | tol 1e-4 | 1.7e-2 | 119.35 | 324 |
| spatial_chain | multibody HHT-α | tol 1e-6 | 9.6e-4 | 221.67 | 1371 |
| spatial_chain | multibody HHT-α | tol 1e-8 | 5.0e-5 | 506.68 | 6238 |
| spatial_chain | multibody HHT-α | tol 1e-10 | 2.5e-6 | 1858.20 | 28354 |
| spatial_chain | multibody Dormand–Prince | tol 1e-4 | 3.0e-6 | 83.19 | 152 |
| spatial_chain | multibody Dormand–Prince | tol 1e-6 | 2.9e-6 | 89.03 | 157 |
| spatial_chain | multibody Dormand–Prince | tol 1e-8 | 4.4e-8 | 149.07 | 310 |
| spatial_chain | multibody Dormand–Prince | tol 1e-10 | 7.0e-10 | 305.97 | 633 |
| tumbler | multibody HHT-α | tol 1e-4 | 1.1e-3 | 10.02 | 304 |
| tumbler | multibody HHT-α | tol 1e-6 | 6.9e-5 | 16.32 | 1201 |
| tumbler | multibody HHT-α | tol 1e-8 | 3.1e-6 | 53.39 | 5516 |
| tumbler | multibody HHT-α | tol 1e-10 | 1.5e-7 | 202.36 | 24535 |
| tumbler | multibody Dormand–Prince | tol 1e-4 | 9.2e-10 | 20.19 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-6 | 9.2e-10 | 22.59 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-8 | 9.2e-10 | 22.52 | 302 |
| tumbler | multibody Dormand–Prince | tol 1e-10 | 2.5e-11 | 33.28 | 601 |
| cart_pendulum | multibody HHT-α | tol 1e-4 | 8.8e-4 | 36.55 | 360 |
| cart_pendulum | multibody HHT-α | tol 1e-6 | 3.8e-5 | 108.94 | 1278 |
| cart_pendulum | multibody HHT-α | tol 1e-8 | 1.7e-6 | 263.92 | 5561 |
| cart_pendulum | multibody HHT-α | tol 1e-10 | 9.8e-8 | 1412.30 | 25539 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-4 | 3.1e-4 | 50.93 | 204 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-6 | 6.3e-5 | 48.85 | 207 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-8 | 1.8e-6 | 68.90 | 327 |
| cart_pendulum | multibody Dormand–Prince | tol 1e-10 | 6.9e-9 | 131.57 | 630 |
| four_bar | multibody HHT-α | tol 1e-4 | 4.6e-3 | 60.95 | 179 |
| four_bar | multibody HHT-α | tol 1e-6 | 1.2e-4 | 91.29 | 635 |
| four_bar | multibody HHT-α | tol 1e-8 | 6.2e-6 | 290.36 | 2821 |
| four_bar | multibody HHT-α | tol 1e-10 | 4.5e-7 | 1676.97 | 13324 |
| four_bar | multibody Dormand–Prince | tol 1e-4 | 2.5e-7 | 49.95 | 102 |
| four_bar | multibody Dormand–Prince | tol 1e-6 | 2.5e-7 | 48.79 | 102 |
| four_bar | multibody Dormand–Prince | tol 1e-8 | 1.3e-9 | 71.75 | 147 |
| four_bar | multibody Dormand–Prince | tol 1e-10 | 8.8e-11 | 124.65 | 302 |

</details>

<details>
<summary>All runs: MuJoCo</summary>

| case | engine | setting | error (m) | wall (ms) | steps |
|---|---|---|---|---|---|
| double_pendulum | MuJoCo RK4 | dt 0.01 | 1.1e-06 | 0.98 | 200 |
| double_pendulum | MuJoCo RK4 | dt 0.005 | 7.7e-08 | 1.75 | 400 |
| double_pendulum | MuJoCo RK4 | dt 0.002 | 2.1e-09 | 4.38 | 1000 |
| double_pendulum | MuJoCo RK4 | dt 0.001 | 1.3e-10 | 8.17 | 2000 |
| double_pendulum | MuJoCo RK4 | dt 0.0005 | 9.2e-12 | 17.69 | 4000 |
| double_pendulum | MuJoCo RK4 | dt 0.0002 | 1.4e-12 | 44.52 | 10000 |
| double_pendulum | MuJoCo RK4 | dt 0.0001 | 1.3e-12 | 81.47 | 20000 |
| double_pendulum | MuJoCo Euler | dt 0.01 | 1.5e-02 | 0.35 | 200 |
| double_pendulum | MuJoCo Euler | dt 0.005 | 7.7e-03 | 0.54 | 400 |
| double_pendulum | MuJoCo Euler | dt 0.002 | 3.1e-03 | 1.20 | 1000 |
| double_pendulum | MuJoCo Euler | dt 0.001 | 1.5e-03 | 2.29 | 2000 |
| double_pendulum | MuJoCo Euler | dt 0.0005 | 7.7e-04 | 4.14 | 4000 |
| double_pendulum | MuJoCo Euler | dt 0.0002 | 3.1e-04 | 10.55 | 10000 |
| double_pendulum | MuJoCo Euler | dt 0.0001 | 1.5e-04 | 21.01 | 20000 |
| spatial_chain | MuJoCo RK4 | dt 0.01 | 1.4e-05 | 0.88 | 150 |
| spatial_chain | MuJoCo RK4 | dt 0.005 | 8.2e-07 | 1.69 | 300 |
| spatial_chain | MuJoCo RK4 | dt 0.002 | 2.1e-08 | 3.81 | 750 |
| spatial_chain | MuJoCo RK4 | dt 0.001 | 1.3e-09 | 7.69 | 1500 |
| spatial_chain | MuJoCo RK4 | dt 0.0005 | 8.0e-11 | 15.09 | 3000 |
| spatial_chain | MuJoCo RK4 | dt 0.0002 | 9.4e-12 | 37.22 | 7500 |
| spatial_chain | MuJoCo RK4 | dt 0.0001 | 8.6e-12 | 75.76 | 15000 |
| spatial_chain | MuJoCo Euler | dt 0.01 | 8.9e-01 | 0.32 | 150 |
| spatial_chain | MuJoCo Euler | dt 0.005 | 3.0e-01 | 0.51 | 300 |
| spatial_chain | MuJoCo Euler | dt 0.002 | 7.5e-02 | 1.26 | 750 |
| spatial_chain | MuJoCo Euler | dt 0.001 | 5.2e-02 | 2.10 | 1500 |
| spatial_chain | MuJoCo Euler | dt 0.0005 | 5.8e-02 | 4.30 | 3000 |
| spatial_chain | MuJoCo Euler | dt 0.0002 | 2.8e-02 | 10.23 | 7500 |
| spatial_chain | MuJoCo Euler | dt 0.0001 | 1.4e-02 | 19.63 | 15000 |
| tumbler | MuJoCo RK4 | dt 0.01 | 7.3e-08 | 1.55 | 300 |
| tumbler | MuJoCo RK4 | dt 0.005 | 4.5e-09 | 2.90 | 600 |
| tumbler | MuJoCo RK4 | dt 0.002 | 1.2e-10 | 7.33 | 1500 |
| tumbler | MuJoCo RK4 | dt 0.001 | 7.6e-12 | 14.27 | 3000 |
| tumbler | MuJoCo RK4 | dt 0.0005 | 1.0e-12 | 27.30 | 6000 |
| tumbler | MuJoCo RK4 | dt 0.0002 | 6.9e-13 | 72.22 | 15000 |
| tumbler | MuJoCo RK4 | dt 0.0001 | 6.7e-13 | 142.22 | 30000 |
| tumbler | MuJoCo Euler | dt 0.01 | 6.1e-02 | 0.59 | 300 |
| tumbler | MuJoCo Euler | dt 0.005 | 3.0e-02 | 1.04 | 600 |
| tumbler | MuJoCo Euler | dt 0.002 | 1.2e-02 | 2.18 | 1500 |
| tumbler | MuJoCo Euler | dt 0.001 | 6.0e-03 | 3.67 | 3000 |
| tumbler | MuJoCo Euler | dt 0.0005 | 3.0e-03 | 7.37 | 6000 |
| tumbler | MuJoCo Euler | dt 0.0002 | 1.2e-03 | 19.00 | 15000 |
| tumbler | MuJoCo Euler | dt 0.0001 | 5.9e-04 | 36.58 | 30000 |
| cart_pendulum | MuJoCo RK4 | dt 0.01 | 3.0e-04 | 1.04 | 200 |
| cart_pendulum | MuJoCo RK4 | dt 0.005 | 4.7e-04 | 1.86 | 400 |
| cart_pendulum | MuJoCo RK4 | dt 0.002 | 1.3e-04 | 4.62 | 1000 |
| cart_pendulum | MuJoCo RK4 | dt 0.001 | 2.7e-05 | 9.34 | 2000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0005 | 3.8e-06 | 34.40 | 4000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0002 | 2.5e-06 | 83.25 | 10000 |
| cart_pendulum | MuJoCo RK4 | dt 0.0001 | 1.8e-07 | 162.52 | 20000 |
| cart_pendulum | MuJoCo Euler | dt 0.01 | 4.8e-03 | 1.08 | 200 |
| cart_pendulum | MuJoCo Euler | dt 0.005 | 2.4e-03 | 1.45 | 400 |
| cart_pendulum | MuJoCo Euler | dt 0.002 | 9.4e-04 | 2.53 | 1000 |
| cart_pendulum | MuJoCo Euler | dt 0.001 | 4.7e-04 | 4.35 | 2000 |
| cart_pendulum | MuJoCo Euler | dt 0.0005 | 2.5e-04 | 12.15 | 4000 |
| cart_pendulum | MuJoCo Euler | dt 0.0002 | 9.4e-05 | 21.88 | 10000 |
| cart_pendulum | MuJoCo Euler | dt 0.0001 | 4.7e-05 | 48.97 | 20000 |
| four_bar | MuJoCo RK4 | dt 0.01 | 2.0e-05 | 1.75 | 100 |
| four_bar | MuJoCo RK4 | dt 0.005 | 1.1e-05 | 3.15 | 200 |
| four_bar | MuJoCo RK4 | dt 0.002 | 2.4e-06 | 8.75 | 500 |
| four_bar | MuJoCo RK4 | dt 0.001 | 6.5e-07 | 14.79 | 1000 |
| four_bar | MuJoCo RK4 | dt 0.0005 | 1.7e-07 | 36.66 | 2000 |
| four_bar | MuJoCo RK4 | dt 0.0002 | 1.8e-08 | 93.64 | 5000 |
| four_bar | MuJoCo RK4 | dt 0.0001 | 1.1e-09 | 189.70 | 10000 |
| four_bar | MuJoCo Euler | dt 0.01 | 7.8e-03 | 0.70 | 100 |
| four_bar | MuJoCo Euler | dt 0.005 | 1.4e-02 | 1.06 | 200 |
| four_bar | MuJoCo Euler | dt 0.002 | 7.4e-03 | 2.14 | 500 |
| four_bar | MuJoCo Euler | dt 0.001 | 3.9e-03 | 3.92 | 1000 |
| four_bar | MuJoCo Euler | dt 0.0005 | 2.0e-03 | 7.99 | 2000 |
| four_bar | MuJoCo Euler | dt 0.0002 | 8.3e-04 | 22.76 | 5000 |
| four_bar | MuJoCo Euler | dt 0.0001 | 4.1e-04 | 47.75 | 10000 |

</details>

<details>
<summary>All runs: Chrono</summary>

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

| links | multibody HHT-α, tol 1e-6 | multibody HHT-α, tol 1e-8 | MuJoCo RK4 | MuJoCo Euler | Chrono HHT |
|---|---|---|---|---|---|
| 10 | 0.15 | 0.36 | 0.16 | 0.04 | 14.4 |
| 50 | 0.91 | 11.4 | 1.23 | 0.66 | 816 |
| 100 | 4.4 | 14.6 | 4.8 | 1.19 | not run |
| 200 | 36.5 | 27.4 | 27.3 | 6.8 | not run |

Notes on the table:
- **Chrono** solves each step with the runner's direct sparse QR, which
  suits its small references but not large models. Its other solvers were
  not tried, so these Chrono figures say nothing about Chrono on large
  models in general. At 50 links one simulated second took 14 minutes, so
  100 and 200 links were not run.
- **MuJoCo** works in joint coordinates. A chain's mass matrix is full, so
  its step grows faster than the link count: 16 µs at 10 links, 2.7 ms at
  200.
- **This crate**: the time per Newton iteration grows faster than the link
  count too: about 25 µs at 10 links, 1.4 ms at 200.

<details>
<summary>This crate's chain runs: steps, Newton iterations, iteration-matrix rebuilds</summary>

| links | engine | setting | wall for 1 s (ms) | steps | per step (µs) | Newton iterations | Jacobians |
|---|---|---|---|---|---|---|---|
| 10 | multibody HHT-α | tol 1e-6 | 146.7 | 730 | 201.0 | 3434 | 91 |
| 10 | multibody HHT-α | tol 1e-8 | 357.0 | 3283 | 108.7 | 14120 | 48 |
| 50 | multibody HHT-α | tol 1e-6 | 911.2 | 805 | 1132.0 | 3617 | 94 |
| 50 | multibody HHT-α | tol 1e-8 | 11439.6 | 3789 | 3019.1 | 16707 | 33 |
| 100 | multibody HHT-α | tol 1e-6 | 4409.3 | 899 | 4904.7 | 4007 | 80 |
| 100 | multibody HHT-α | tol 1e-8 | 14648.8 | 4291 | 3413.8 | 20260 | 7 |
| 200 | multibody HHT-α | tol 1e-6 | 36482.5 | 1099 | 33196.1 | 5096 | 42 |
| 200 | multibody HHT-α | tol 1e-8 | 27447.9 | 4495 | 6106.3 | 20235 | 3 |

</details>

Two things in these runs are slower than they need to be.

**Subnormal numbers.** Some quantities decay into the subnormal range
(below 2.2e-308), where x86 arithmetic is many times slower. Here are the
same runs with the processor told to flush subnormals to zero (FTZ/DAZ,
set in the bench process for this test only). The steps, Newton
iterations and rebuilds were identical, so the solution path is the same
and only the arithmetic is faster:

| links | tolerance | as is | subnormals flushed |
|---|---|---|---|
| 50 | 1e-6 | 0.86 s | 1.04 s |
| 50 | 1e-8 | 12.2 s | 5.6 s |
| 200 | 1e-6 | 38.9 s | 11.1 s |
| 200 | 1e-8 | 30.9 s | 31.6 s |

This also explains why the tighter tolerance finished sooner at 200
links. Whether a run meets subnormals at all depends on its steps.
`examples/scaling.rs` simulates the same 200-link chain at tol 1e-6 with
output every 50 ms instead of every 10 ms. Its steps fall differently
(1000 against 1099), it stays clear of subnormals, and it takes 7.2 s.
A library cannot set the flush flag for its caller, so the fix is to
keep the state out of that range.

**The residual evaluation.** Timers inside the integrator at 200 links
(test instrumentation, not shipped), during the tol 1e-8 run:

| part | each | share of the run |
|---|---|---|
| residual evaluation | 0.9 ms | two-thirds |
| sparse solve | 60 µs | 5 % |
| iteration-matrix rebuild (finite differences, sparse LDLᵀ) | 16 ms + 4.6 ms | under 1 % |

The rest goes to the per-step work around the Newton iterations: the
problem rebuilt for each step, the final evaluation and the error
estimate. With subnormals in the state (the tol 1e-6 run), the same
evaluation took 3.7 ms. The rebuild is cheap; the evaluation is what
to make faster.

## One call, as an agent makes it

One call each on Tier C's four-bar (gravity, four revolutes, one of them
closing the loop), as an agent's tool would make it:

| call on the four-bar | wall (ms) |
|---|---|
| position_ic (assemble) | 0.062 |
| static_equilibrium | 1.633 |
| reactions at it | 0.055 |
| modal_analysis | 2.481 |
| linear_plant | 2.582 |
| its frequency response at 100 frequencies | 0.031 |
| simulate 1 s (HHT-α, tol 1e-6, 101 frames) | 46.643 |
| a modal study as JSON in and out | 4.213 |
| kinematic_sweep, crank driven, 101 frames | 4.964 |

## What it means

- **An agent's calls on a mechanism of this size**, tens of bodies, come
  back fast:
  - assembly, statics, reactions, modes, a linear plant, its frequency
    response and a kinematic sweep each take 0.03 to 5 ms;
  - a simulation of 1 to 3 s of motion takes 10 to 300 ms, depending on
    the integrator and the accuracy asked for.

  A model's turn takes seconds, so the solver is not what an agent waits
  on.
- **At equal accuracy**:
  - MuJoCo is 7 to 88 times faster on small open trees.
  - This crate's Dormand–Prince is 2.6 times faster on the closed
    four-bar at 1e-8, and reaches accuracies on the stiff case that
    MuJoCo's RK4 does not.
  - Chrono's HHT is 3 to 14 times slower than this crate's
    Dormand–Prince.
  - MuJoCo's default Euler does not reach 1e-6 on any case.
- **Pick the integrator for the job**:
  - Dormand–Prince for accurate smooth motion.
  - HHT-α for contact, stiff elements and events. Its tolerance is a
    per-step target, not the error of the run.
- **Hundreds of bodies**: one simulated second takes 11 to 39 s at 200
  links. That is fine for batch work, not for interactive use. Two
  measured causes are left to fix: subnormal arithmetic (up to 3.5 times
  at 200 links) and the cost of one residual evaluation. That evaluation
  takes 6 to 60 times as long as MuJoCo's on small models, and grows
  faster than the link count.
