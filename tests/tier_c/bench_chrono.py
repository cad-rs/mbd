"""Performance benchmark, Chrono's half (docs/PERFORMANCE.md): every case
the bench example exported (<dir>/bench.txt) run on Chrono's index-3 HHT
(run_chrono.py's scene and solver, its Newton tolerance loosened to
1e-6) at several time steps; the largest distance of a body origin from
the reference (<dir>/<case>.reference.json)
over the output times, and the wall time of the stepping (the least of
three runs, the system built outside the clock; Python calls each step).
Then the chains (<dir>/chains.txt), one simulated second each (the least
of two runs).
Usage: bench_chrono.py <dir>."""

import importlib.util
import json
import math
import pathlib
import sys
import time

# The Tier C runner's scene builder (it loads pychrono.core alone).
spec = importlib.util.spec_from_file_location("run_chrono", pathlib.Path(__file__).with_name("run_chrono.py"))
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)

# The Tier C runner solves each HHT step's Newton iterations to 1e-10, for
# its references. At 1e-6 the errors here are the same to the digits shown
# and the small steps up to seven times cheaper (the four-bar at 0.1 ms:
# 130 µs a step against 920), so the benchmark times Chrono at that.
runner.HHT_TOLERANCE = 1.0e-6

STEPS = [1e-3, 5e-4, 2e-4, 1e-4, 5e-5]


def run(scene, end, hout, step):
    """The body origins at the output times, and the stepping's wall time."""
    system, bodies, _ = runner.build(scene)
    names = sorted(bodies)

    def origins():
        return {n: bodies[n][0].GetFrameRefToAbs().GetPos() for n in names}

    out = {n: [] for n in names}

    def record():
        for n, p in origins().items():
            out[n].append((p.x, p.y, p.z))

    record()
    steps = round(hout / step)
    count = round(end / hout)
    clock = time.perf_counter()
    for _ in range(count):
        for _ in range(steps):
            system.DoStepDynamics(step)
        record()
    return out, time.perf_counter() - clock


def deviation(ours, reference):
    worst = 0.0
    for name, poses in reference["bodies"].items():
        for got, want in zip(ours[name], poses):
            d = math.dist(got, want[:3])
            worst = max(worst, d if math.isfinite(d) else math.inf)
    return worst


def main() -> None:
    # The tables carry µ; a Windows console would not take it (-I ignores PYTHONIOENCODING).
    sys.stdout.reconfigure(encoding="utf-8")
    src = pathlib.Path(sys.argv[1])
    print(f"Chrono {runner.chrono_version()}")
    print("| case | engine | setting | error (m) | wall (ms) | steps |")
    print("|---|---|---|---|---|---|")
    for line in (src / "bench.txt").read_text().splitlines():
        name, end, hout = line.split()
        end, hout = float(end), float(hout)
        scene = json.loads((src / f"{name}.chrono.json").read_text())
        reference = json.loads((src / f"{name}.reference.json").read_text())
        for step in STEPS:
            best, error = math.inf, math.inf
            for _ in range(3):
                out, wall = run(scene, end, hout, step)
                best = min(best, wall)
                error = deviation(out, reference)
            shown = "diverged" if not math.isfinite(error) else f"{error:.1e}"
            print(f"| {name} | Chrono HHT | dt {step:g} | {shown} | {best * 1e3:.1f} | {round(end / step)} |", flush=True)
    chains = src / "chains.txt"
    if chains.exists():
        print()
        print("| links | engine | setting | wall for 1 s (ms) | steps | per step (µs) |")
        print("|---|---|---|---|---|---|")
        for line in chains.read_text().splitlines():
            name, end, hout = line.split()
            scene = json.loads((src / f"{name}.chrono.json").read_text())
            step = runner.HHT_STEP
            wall = min(run(scene, float(end), float(hout), step)[1] for _ in range(2))
            steps = round(float(end) / step)
            links = name.removeprefix("chain")
            print(f"| {links} | Chrono HHT | dt {step:g} | {wall * 1e3:.0f} | {steps} | {wall * 1e6 / steps:.1f} |", flush=True)


if __name__ == "__main__":
    main()
