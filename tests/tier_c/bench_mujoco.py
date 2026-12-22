"""Performance benchmark, MuJoCo's half (docs/PERFORMANCE.md): every case
the bench example exported (<dir>/bench.txt: name end hout) run at several
time steps with RK4 and with MuJoCo's default (semi-implicit) Euler; the
largest distance of a body origin from the reference
(<dir>/<case>.reference.json, this crate's Dormand–Prince at 1e-12) over
the output times, and the wall time of the stepping (the least of three
runs, the model built and the origins computed outside the clock). Then the chains
(<dir>/chains.txt), one simulated second each.
Usage: bench_mujoco.py <dir>."""

import json
import math
import pathlib
import sys
import time

import mujoco

STEPS = [1e-2, 5e-3, 2e-3, 1e-3, 5e-4, 2e-4, 1e-4]
INTEGRATORS = {"RK4": mujoco.mjtIntegrator.mjINT_RK4, "Euler": mujoco.mjtIntegrator.mjINT_EULER}


def run(model, end, hout, names):
    """The body origins at the output times, and the stepping's wall time.
    After mj_step, data.xpos still holds the poses of the step's last
    stage, not of its result: the clock keeps the coordinates, and the
    origins come from them afterwards."""
    data = mujoco.MjData(model)
    if model.nkey:
        mujoco.mj_resetDataKeyframe(model, data, 0)
    mujoco.mj_forward(model, data)
    steps = round(hout / model.opt.timestep)
    count = round(end / hout)
    kept = [data.qpos.copy()]
    clock = time.perf_counter()
    for _ in range(count):
        mujoco.mj_step(model, data, nstep=steps)
        kept.append(data.qpos.copy())
    wall = time.perf_counter() - clock
    out = {n: [] for n in names}
    for qpos in kept:
        data.qpos[:] = qpos
        mujoco.mj_kinematics(model, data)
        for n in names:
            out[n].append(list(data.body(n).xpos))
    return out, wall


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
    print(f"MuJoCo {mujoco.__version__}")
    print("| case | engine | setting | error (m) | wall (ms) | steps |")
    print("|---|---|---|---|---|---|")
    for line in (src / "bench.txt").read_text().splitlines():
        name, end, hout = line.split()
        end, hout = float(end), float(hout)
        reference = json.loads((src / f"{name}.reference.json").read_text())
        names = list(reference["bodies"])
        model = mujoco.MjModel.from_xml_path(str(src / f"{name}.xml"))
        for label, integrator in INTEGRATORS.items():
            for dt in STEPS:
                model.opt.integrator = integrator
                model.opt.timestep = dt
                best, error = math.inf, math.inf
                for _ in range(3):
                    out, wall = run(model, end, hout, names)
                    best = min(best, wall)
                    error = deviation(out, reference)
                    if not math.isfinite(error):
                        break
                shown = "diverged" if not math.isfinite(error) else f"{error:.1e}"
                print(f"| {name} | MuJoCo {label} | dt {dt:g} | {shown} | {best * 1e3:.2f} | {round(end / dt)} |")
    chains = src / "chains.txt"
    if chains.exists():
        print()
        print("| links | engine | setting | wall for 1 s (ms) | steps | per step (µs) |")
        print("|---|---|---|---|---|---|")
        for line in chains.read_text().splitlines():
            name, end, hout = line.split()
            model = mujoco.MjModel.from_xml_path(str(src / f"{name}.xml"))
            names = [model.body(i).name for i in range(1, model.nbody)]
            for label, integrator in INTEGRATORS.items():
                model.opt.integrator = integrator
                model.opt.timestep = 1e-4
                best = min(run(model, float(end), float(hout), names)[1] for _ in range(3))
                steps = round(float(end) / model.opt.timestep)
                links = name.removeprefix("chain")
                print(f"| {links} | MuJoCo {label} | dt 1e-4 | {best * 1e3:.1f} | {steps} | {best * 1e6 / steps:.2f} |")


if __name__ == "__main__":
    main()
