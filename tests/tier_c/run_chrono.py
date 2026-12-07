"""Tier C Chrono reference runner: simulate every exported Chrono scene
(<case>.chrono.json, listed in chrono.txt) with Project Chrono's SMC
penalty contact — or its NSC contact where the scene has rolling or spin
friction, which only NSC has — and write <out>/<case>.json in the MuJoCo
reference format (body-frame poses and energy per output time).
Usage: run_chrono.py <export dir> <output dir>."""

import importlib.util
import json
import math
import pathlib
import sys
import types


def load_core():
    """pychrono.core alone. The package's __init__ imports every module it
    ships (vsg3d, irrlicht, sensor, ...), and one of them stops on a modal
    'Failed loading SDL3 library' dialog (PyChrono 10.0.0 on Windows); the
    runner needs none of them."""
    spec = importlib.util.find_spec("pychrono")
    package = types.ModuleType("pychrono")
    package.__path__ = list(spec.submodule_search_locations)
    sys.modules["pychrono"] = package
    import pychrono.core

    return pychrono.core


def chrono_version() -> str:
    # The bindings do not export the version; the conda package records it.
    for record in (pathlib.Path(sys.prefix) / "conda-meta").glob("pychrono-*.json"):
        return json.loads(record.read_text())["version"]
    return "unknown version"


chrono = load_core()

# Chrono evaluates a contact's force once per step, from the state at its
# start: the step sets the accuracy (first order), see tests/tier_c/README.md.
STEP = 1.0e-6

# The NSC contact is solved implicitly, as a complementarity problem per
# step (first order too); its step and the iterations of its solver.
NSC_STEP = 1.0e-5
NSC_ITERATIONS = 200

# The fixed ground's mass: Chrono's contact damping takes the pair's
# effective mass from both bodies' masses, fixed ones included.
GROUND_MASS = 1.0e30

# Half-extents of the box standing in for a plane, and its half-thickness.
PLANE_HALF = 10.0
PLANE_THICKNESS = 1.0

# Tangential damping per unit effective mass (1/s): friction saturates at
# μ·N from a slip of μ·N/(gt·m), a few 1e-4 m/s here (regularized Coulomb).
TANGENTIAL_DAMPING = 1.0e4

# Bullet's collision margin, per collision model. Up to that penetration a
# contact is found by GJK on the shapes shrunk by it — fast and smooth;
# beyond, by EPA, which makes a ball resting on the plane jitter and gain
# speed (rolling_sphere: 2e-3 at a 1e-5 margin). Chrono's default is 1 cm.
MARGIN = 1.0e-2

# The margin of a box that is a box (not the plane's stand-in): Bullet
# rounds a box's edges and corners by its margin, which deflects a ball
# glancing off an edge by 0.1 at 1 cm (sphere_box_edge); 1e-6 leaves 2e-5.
# Box-box and capsule-box contact do not depend on it.
SHARP_MARGIN = 1.0e-6

# A quarter turn about X: Y onto Z.
CAPSULE_TURN = chrono.QuatFromAngleX(0.5 * math.pi)


def vec(v):
    return chrono.ChVector3d(*v)


def quat(q):
    return chrono.ChQuaterniond(*q)


def is_nsc(scene) -> bool:
    return any(c.get("rolling") or c.get("spin") for c in scene["contacts"])


def build(scene):
    exponents = {c["exponent"] for c in scene["contacts"]}
    if len(exponents) != 1:
        raise ValueError("Chrono's SMC force model is one per system")
    hertz = exponents.pop() == 1.5
    if is_nsc(scene):
        if hertz:
            raise ValueError("the NSC contact's compliance is linear")
        system = chrono.ChSystemNSC()
        # Rolling and spin friction need a cone solver: APGD.
        system.SetSolverType(chrono.ChSolver.Type_APGD)
        solver = system.GetSolver().AsIterative()
        solver.SetMaxIterations(NSC_ITERATIONS)
        solver.SetTolerance(1.0e-12)
    else:
        system = chrono.ChSystemSMC()
        system.SetContactForceModel(chrono.ChSystemSMC.Hertz if hertz else chrono.ChSystemSMC.Hooke)
        system.UseMaterialProperties(False)
    system.SetCollisionSystemType(chrono.ChCollisionSystem.Type_BULLET)
    system.SetGravitationalAcceleration(vec(scene["gravity"]))
    # Hertz: kn = sqrt(R·δ)·kn_material, R the effective curvature radius.
    chrono.ChCollisionInfo.SetDefaultEffectiveCurvatureRadius(1.0)
    owners = [g["body"] for c in scene["contacts"] for g in c["geometries"] if g["body"]]
    if len(owners) != len(set(owners)):
        raise ValueError("a body in two contacts: its shapes would all collide, and share one margin")

    def ground():
        # One fixed body per ground geometry: each its own model and margin.
        body = chrono.ChBody()
        body.SetFixed(True)
        body.SetMass(GROUND_MASS)
        system.Add(body)
        return body

    bodies = {}
    for b in scene["bodies"]:
        body = chrono.ChBody()
        body.SetMass(b["mass"])
        body.SetInertiaXX(vec(b["inertia"]))
        body.SetPos(vec(b["position"]))
        body.SetRot(quat(b["rotation"]))
        body.SetPosDt(vec(b["velocity"]))
        body.SetAngVelParent(vec(b["angular_velocity"]))
        system.Add(body)
        bodies[b["name"]] = (body, b)

    for c in scene["contacts"]:
        masses = [bodies[g["body"]][1]["mass"] if g["body"] else math.inf for g in c["geometries"]]
        effective = 1.0 / sum(1.0 / m for m in masses)
        if isinstance(system, chrono.ChSystemNSC):
            # The normal is compliant — a spring 1/compliance with damping
            # dampingF/compliance, solved implicitly — so a resting body
            # sinks to this crate's penetration; sliding, rolling and spin
            # friction are rigid (Coulomb, no regularization).
            material = chrono.ChContactMaterialNSC()
            # Two shapes' compliances add (springs in series): half each.
            material.SetCompliance(0.5 / c["stiffness"])
            material.SetDampingF(c["damping"] / c["stiffness"])
            material.SetFriction(c["mu"] or 0.0)
            material.SetRollingFriction(c.get("rolling") or 0.0)
            material.SetSpinningFriction(c.get("spin") or 0.0)
        else:
            material = chrono.ChContactMaterialSMC()
            material.SetKn(c["stiffness"])
            material.SetGn(c["damping"] / effective)
            material.SetKt(0.0)
            material.SetGt(TANGENTIAL_DAMPING if c["mu"] else 0.0)
            material.SetFriction(c["mu"] or 0.0)
        material.SetRestitution(0.0)
        for g in c["geometries"]:
            owner = bodies[g["body"]][0] if g["body"] else ground()
            frame = chrono.ChFramed(vec(g["position"]), quat(g["rotation"]))
            if g["shape"] == "sphere":
                shape = chrono.ChCollisionShapeSphere(material, g["radius"])
            elif g["shape"] == "capsule":
                shape = chrono.ChCollisionShapeCapsule(material, g["radius"], 2.0 * g["half_length"])
                # Chrono 10.0.0's Bullet capsule lies along its shape frame's
                # Y axis (Bullet's own convention; its header says Z): turn Y
                # onto the marker's Z, the capsule's axis in this crate.
                frame = chrono.ChFramed(vec(g["position"]), quat(g["rotation"]) * CAPSULE_TURN)
            elif g["shape"] == "box":
                h = g["half_extents"]
                shape = chrono.ChCollisionShapeBox(material, 2.0 * h[0], 2.0 * h[1], 2.0 * h[2])
            elif g["shape"] == "plane":
                shape = chrono.ChCollisionShapeBox(
                    material, 2.0 * PLANE_HALF, 2.0 * PLANE_HALF, 2.0 * PLANE_THICKNESS
                )
                # The box's top face on the plane: its centre one half-thickness below.
                offset = chrono.ChFramed(chrono.ChVector3d(0, 0, -PLANE_THICKNESS), chrono.QUNIT)
                frame = frame * offset
            else:
                raise ValueError(g["shape"])
            # A body's model takes the default margin when its first shape comes.
            chrono.ChCollisionModel.SetDefaultSuggestedMargin(SHARP_MARGIN if g["shape"] == "box" else MARGIN)
            owner.AddCollisionShape(shape, frame)
            owner.EnableCollision(True)
    return system, bodies


def run(scene, end: float, hout: float) -> dict:
    system, bodies = build(scene)
    nsc = is_nsc(scene)
    step = NSC_STEP if nsc else STEP
    steps = round(hout / step)
    count = round(end / hout)
    names = sorted(bodies)
    gravity = scene["gravity"]
    out = {n: [] for n in names}
    times, energy = [], []

    def record(t: float) -> None:
        times.append(t)
        potential = kinetic = 0.0
        for n in names:
            body, data = bodies[n]
            p, q = body.GetPos(), body.GetRot()
            out[n].append([p.x, p.y, p.z, q.e0, q.e1, q.e2, q.e3])
            m = data["mass"]
            potential -= m * (gravity[0] * p.x + gravity[1] * p.y + gravity[2] * p.z)
            v, w = body.GetPosDt(), body.GetAngVelLocal()
            inertia = data["inertia"]
            kinetic += 0.5 * m * (v.x * v.x + v.y * v.y + v.z * v.z)
            kinetic += 0.5 * (inertia[0] * w.x * w.x + inertia[1] * w.y * w.y + inertia[2] * w.z * w.z)
        energy.append([potential, kinetic])

    record(0.0)
    for k in range(1, count + 1):
        for _ in range(steps):
            system.DoStepDynamics(step)
        record(k * hout)
    return {
        "source": f"Chrono {chrono_version()}, {'NSC' if nsc else 'SMC'}, dt = {step}",
        "times": times,
        "bodies": out,
        "energy": energy,
    }


def main() -> None:
    src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    dst.mkdir(parents=True, exist_ok=True)
    for line in (src / "chrono.txt").read_text().splitlines():
        name, end, hout = line.split()
        scene = json.loads((src / f"{name}.chrono.json").read_text())
        ref = run(scene, float(end), float(hout))
        (dst / f"{name}.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.json')} ({len(ref['times'])} frames)")


if __name__ == "__main__":
    main()
