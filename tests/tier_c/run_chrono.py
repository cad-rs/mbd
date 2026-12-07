"""Tier C Chrono reference runner: simulate every exported Chrono scene
(<case>.chrono.json, listed in chrono.txt) with Project Chrono's SMC
penalty contact — or its NSC contact where the scene has rolling or spin
friction, which only NSC has; a multibody system without contact on its
HHT integrator — and write <out>/<case>.json in the MuJoCo reference
format (body-frame poses and energy per output time).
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

# A multibody system without contact runs on Chrono's index-3 HHT
# integrator (second order) with a direct sparse QR solve: its step, its α
# (Chrono's default) and its Newton iterations and tolerance.
HHT_STEP = 5.0e-5
HHT_ALPHA = -0.2
HHT_ITERATIONS = 50
HHT_TOLERANCE = 1.0e-10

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


def kind(scene) -> str:
    """The Chrono system a scene runs in: NSC where a contact has rolling or
    spin friction (only NSC has them), SMC for other contact, and HHT — the
    index-3 HHT integrator — for a multibody system without contact."""
    contacts = scene.get("contacts", [])
    if any(c.get("rolling") or c.get("spin") for c in contacts):
        return "NSC"
    return "SMC" if contacts else "HHT"


def build(scene):
    """The Chrono system of a scene, its free bodies by name (body, data)
    and its springs (spring data, Chrono element)."""
    contacts = scene.get("contacts", [])
    system_kind = kind(scene)
    if system_kind == "HHT":
        system = chrono.ChSystemNSC()
        system.SetSolver(chrono.ChSolverSparseQR())
        system.SetTimestepperType(chrono.ChTimestepper.Type_HHT)
        hht = chrono.CastToChTimestepperHHT(system.GetTimestepper())
        hht.SetAlpha(HHT_ALPHA)
        hht.SetStepControl(False)
        hht.SetMaxIters(HHT_ITERATIONS)
        hht.SetRelTolerance(HHT_TOLERANCE)
        hht.SetAbsTolerances(HHT_TOLERANCE)
    else:
        exponents = {c["exponent"] for c in contacts}
        if len(exponents) != 1:
            raise ValueError("Chrono's SMC force model is one per system")
        hertz = exponents.pop() == 1.5
        if system_kind == "NSC":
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
        # Hertz: kn = sqrt(R·δ)·kn_material, R the effective curvature radius.
        chrono.ChCollisionInfo.SetDefaultEffectiveCurvatureRadius(1.0)
    system.SetGravitationalAcceleration(vec(scene["gravity"]))
    owners = [g["body"] for c in contacts for g in c["geometries"] if g["body"]]
    if len(owners) != len(set(owners)):
        raise ValueError("a body in two contacts: its shapes would all collide, and share one margin")

    def fixed():
        body = chrono.ChBody()
        body.SetFixed(True)
        body.SetMass(GROUND_MASS)
        system.Add(body)
        return body

    grounds = []

    def ground():
        # The joints' and springs' ground: one fixed body.
        if not grounds:
            grounds.append(fixed())
        return grounds[0]

    bodies = {}
    for b in scene["bodies"]:
        # The reference frame is the body origin, the centre of mass off it.
        body = chrono.ChBodyAuxRef()
        body.SetMass(b["mass"])
        body.SetInertiaXX(vec(b["inertia"]))
        body.SetFrameCOMToRef(chrono.ChFramed(vec(b["com"]), chrono.QUNIT))
        body.SetFrameRefToAbs(chrono.ChFramed(vec(b["position"]), quat(b["rotation"])))
        w = vec(b["angular_velocity"])
        offset = quat(b["rotation"]).Rotate(vec(b["com"]))
        body.SetPosDt(vec(b["velocity"]) + w.Cross(offset))
        body.SetAngVelParent(w)
        system.Add(body)
        bodies[b["name"]] = (body, b)

    def owner(placed):
        return bodies[placed["body"]][0] if placed["body"] else ground()

    def frame(placed):
        return chrono.ChFramed(vec(placed["position"]), quat(placed["rotation"]))

    links = {
        "revolute": chrono.ChLinkLockRevolute,
        "prismatic": chrono.ChLinkLockPrismatic,
        "spherical": chrono.ChLinkLockSpherical,
    }
    joints = {}
    for j in scene.get("joints", []):
        link = links[j["kind"]]()
        # Both markers' world frames at the start.
        link.Initialize(owner(j["first"]), owner(j["second"]), False, frame(j["first"]), frame(j["second"]))
        system.AddLink(link)
        joints[j["id"]] = link

    springs = []
    for s in scene.get("springs", []):
        if s["kind"] == "joint":
            link = joints[s["joint"]]
            # The lock joint's own spring-damper on its free coordinate.
            force = link.ForceZ() if s["slot"] == "translation" else link.ForceRz()
            force.SetActive(True)
            force.SetSpringCoefficient(s["stiffness"])
            force.SetDampingCoefficient(s["damping"])
            springs.append((s, link))
        else:
            spring = chrono.ChLinkTSDA()
            spring.Initialize(
                owner(s["first"]),
                owner(s["second"]),
                False,
                vec(s["first"]["position"]),
                vec(s["second"]["position"]),
            )
            spring.SetRestLength(s["free_length"])
            spring.SetSpringCoefficient(s["stiffness"])
            spring.SetDampingCoefficient(s["damping"])
            system.AddLink(spring)
            springs.append((s, spring))

    for c in contacts:
        masses = [bodies[g["body"]][1]["mass"] if g["body"] else math.inf for g in c["geometries"]]
        effective = 1.0 / sum(1.0 / m for m in masses)
        if system_kind == "NSC":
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
            # One fixed body per ground geometry: each its own model and margin.
            owner_body = bodies[g["body"]][0] if g["body"] else fixed()
            shape_frame = frame(g)
            if g["shape"] == "sphere":
                shape = chrono.ChCollisionShapeSphere(material, g["radius"])
            elif g["shape"] == "capsule":
                shape = chrono.ChCollisionShapeCapsule(material, g["radius"], 2.0 * g["half_length"])
                # Chrono 10.0.0's Bullet capsule lies along its shape frame's
                # Y axis (Bullet's own convention; its header says Z): turn Y
                # onto the marker's Z, the capsule's axis in this crate.
                shape_frame = chrono.ChFramed(vec(g["position"]), quat(g["rotation"]) * CAPSULE_TURN)
            elif g["shape"] == "box":
                h = g["half_extents"]
                shape = chrono.ChCollisionShapeBox(material, 2.0 * h[0], 2.0 * h[1], 2.0 * h[2])
            elif g["shape"] == "plane":
                shape = chrono.ChCollisionShapeBox(
                    material, 2.0 * PLANE_HALF, 2.0 * PLANE_HALF, 2.0 * PLANE_THICKNESS
                )
                # The box's top face on the plane: its centre one half-thickness below.
                offset = chrono.ChFramed(chrono.ChVector3d(0, 0, -PLANE_THICKNESS), chrono.QUNIT)
                shape_frame = shape_frame * offset
            else:
                raise ValueError(g["shape"])
            # A body's model takes the default margin when its first shape comes.
            chrono.ChCollisionModel.SetDefaultSuggestedMargin(SHARP_MARGIN if g["shape"] == "box" else MARGIN)
            owner_body.AddCollisionShape(shape, shape_frame)
            owner_body.EnableCollision(True)
    if system_kind == "HHT":
        # HHT starts from the accelerations the state holds; they are zero
        # until solved for, and a zero start costs a first-order error over
        # the whole run (the deviations halved with the step). Solving for
        # them (assembly at the acceleration level) also moves the
        # velocities on by the accelerations over 1 µs, which the tumbler
        # turned into 4e-6 rad: the velocities are put back.
        start = [(body, body.GetPosDt(), body.GetAngVelParent()) for body, _ in bodies.values()]
        start = [(body, vec((v.x, v.y, v.z)), vec((w.x, w.y, w.z))) for body, v, w in start]
        system.DoAssembly(chrono.ACCELERATION)
        for body, v, w in start:
            body.SetPosDt(v)
            body.SetAngVelParent(w)
    return system, bodies, springs


def spring_energy(data, element) -> float:
    """A spring's stored energy, ½·k·x²: x the joint coordinate (the lock
    joint's relative frame) or the stretch of a point-to-point spring."""
    if data["kind"] == "joint":
        rel = element.GetRelCoordsys()
        if data["slot"] == "translation":
            x = rel.pos.z
        else:
            x = 2.0 * math.atan2(rel.rot.e3, rel.rot.e0)
    else:
        x = element.GetLength() - data["free_length"]
    return 0.5 * data["stiffness"] * x * x


def run(scene, end: float, hout: float) -> dict:
    system, bodies, springs = build(scene)
    system_kind = kind(scene)
    step = {"SMC": STEP, "NSC": NSC_STEP, "HHT": HHT_STEP}[system_kind]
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
            ref = body.GetFrameRefToAbs()
            p, q = ref.GetPos(), ref.GetRot()
            out[n].append([p.x, p.y, p.z, q.e0, q.e1, q.e2, q.e3])
            m = data["mass"]
            c = body.GetPos()
            potential -= m * (gravity[0] * c.x + gravity[1] * c.y + gravity[2] * c.z)
            v, w = body.GetPosDt(), body.GetAngVelLocal()
            inertia = data["inertia"]
            kinetic += 0.5 * m * (v.x * v.x + v.y * v.y + v.z * v.z)
            kinetic += 0.5 * (inertia[0] * w.x * w.x + inertia[1] * w.y * w.y + inertia[2] * w.z * w.z)
        potential += sum(spring_energy(s, e) for s, e in springs)
        energy.append([potential, kinetic])

    record(0.0)
    for k in range(1, count + 1):
        for _ in range(steps):
            system.DoStepDynamics(step)
        record(k * hout)
    return {
        "source": f"Chrono {chrono_version()}, {system_kind}, dt = {step}",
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
