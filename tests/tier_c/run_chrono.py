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

# A joint limit's penalty spring starts a cushion before the limit's end:
# an end one cushion past the stop puts the spring on the stop. An open
# end goes far away: on a translation 1e6 m; on a rotation ±π, because
# the limit's hard ends work on the half-angle's sine, where −1e6 rad
# wraps round to a lower end near −0.35 rad that kicked a pendulum
# starting below it.
LIMIT_CUSHION = 1.0
FAR = 1.0e6

# A lock joint's limit brings unilateral constraints at its two ends, even
# as a penalty: a direct solve (HHT's) takes them for equalities and puts
# the body midway between the ends. A system with limits therefore runs on
# the NSC default (implicit Euler, first order) with the APGD cone solver:
# its step and iterations.
LIMIT_STEP = 1.0e-5
LIMIT_ITERATIONS = 200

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

# The margin of a box that is a box (not the plane's stand-in), and of a
# convex hull: Bullet
# rounds a box's edges and corners by its margin, which deflects a ball
# glancing off an edge by 0.1 at 1 cm (sphere_box_edge); 1e-6 leaves 2e-5.
# Box-box and capsule-box contact do not depend on it.
SHARP_MARGIN = 1.0e-6

# A quarter turn about X: Y onto Z.
CAPSULE_TURN = chrono.QuatFromAngleX(0.5 * math.pi)


def vec(v):
    return chrono.ChVector3d(*v)


def point2(x, y):
    return chrono.ChVector3d(x, y, 0.0)


def disc_path(cx, cy, r):
    """A disc as Chrono's 2D path: two half arcs, clockwise."""
    path = chrono.ChLinePath()
    centre = chrono.ChCoordsysd(point2(cx, cy))
    path.AddSubLine(chrono.ChLineArc(centre, r, 2.0 * math.pi, math.pi, False))
    path.AddSubLine(chrono.ChLineArc(centre, r, math.pi, 0.0, False))
    path.SetClosed(True)
    return path


# A flat face against a cam: a rectangle this wide either way and this deep
# behind the face, in the follower's plane (m).
FACE_HALF_WIDTH = 0.2
FACE_DEPTH = 0.02


def face_path(position, rotation):
    """A flat face (the marker's XY plane, material on its -Z side) as
    Chrono's 2D path in its body's XY plane, the cam's: a long thin
    rectangle whose top edge is the face, listed clockwise like any solid
    here. Returned with the frame it is drawn in, the body's own."""
    n = quat(rotation).Rotate(chrono.ChVector3d(0, 0, 1))
    length = math.hypot(n.x, n.y)
    nx, ny = n.x / length, n.y / length
    tx, ty = -ny, nx
    px, py = position[0], position[1]
    w, h = FACE_HALF_WIDTH, FACE_DEPTH
    corners = [
        (px + w * tx, py + w * ty),
        (px - w * tx, py - w * ty),
        (px - w * tx - h * nx, py - w * ty - h * ny),
        (px + w * tx - h * nx, py + w * ty - h * ny),
    ]
    area = 0.5 * sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(corners, corners[1:] + corners[:1]))
    if area > 0.0:
        corners.reverse()
    path = chrono.ChLinePath()
    for a, b in zip(corners, corners[1:] + corners[:1]):
        path.AddSubLine(chrono.ChLineSegment(point2(*a), point2(*b)))
    path.SetClosed(True)
    return path, chrono.ChFramed()


def profile_path(segments):
    """A cam profile (gcs's sketch curves) as Chrono's 2D path.

    Chrono 10.0.0's Bullet collides 2D paths with 2D paths only (a lone arc
    shape or a sphere is left out of the model), and takes a solid's
    outline clockwise: a disc listed counter-clockwise falls through a
    clockwise floor, and through either as a single arc. The scenes' profiles
    run counter-clockwise end to end (cases.rs), so each segment is turned
    round and the order reversed."""
    if len(segments) == 1 and segments[0]["kind"] == "Circle":
        cx, cy, r = segments[0]["params"]
        return disc_path(cx, cy, r)
    pieces, area = [], 0.0
    for seg in segments:
        k, q = seg["kind"], seg["params"]
        if k == "Line":
            a, b = (q[0], q[1]), (q[2], q[3])
            area += 0.5 * (a[0] * b[1] - b[0] * a[1])
            pieces.append(("line", a, b))
        elif k == "Arc":
            cx, cy, r, start = q[0], q[1], q[2], q[3]
            sweep = (q[4] - start) % (2.0 * math.pi) or 2.0 * math.pi
            end = start + sweep
            a = (cx + r * math.cos(start), cy + r * math.sin(start))
            b = (cx + r * math.cos(end), cy + r * math.sin(end))
            area += 0.5 * (r * (cx * (math.sin(end) - math.sin(start)) - cy * (math.cos(end) - math.cos(start))) + r * r * sweep)
            pieces.append(("arc", a, b, (cx, cy, r, start, end)))
        else:
            raise ValueError(f"profile segment {k}")
    for before, after in zip(pieces, pieces[1:] + pieces[:1]):
        if math.dist(before[2], after[1]) > 1e-9:
            raise ValueError("the runner takes a profile counter-clockwise end to end")
    if area <= 0.0:
        raise ValueError("the runner takes a profile counter-clockwise end to end")
    path = chrono.ChLinePath()
    for piece in reversed(pieces):
        if piece[0] == "line":
            path.AddSubLine(chrono.ChLineSegment(point2(*piece[2]), point2(*piece[1])))
        else:
            cx, cy, r, start, end = piece[3]
            path.AddSubLine(chrono.ChLineArc(chrono.ChCoordsysd(point2(cx, cy)), r, end, start, False))
    path.SetClosed(True)
    return path


def quat(q):
    return chrono.ChQuaterniond(*q)


def kind(scene) -> str:
    """The Chrono system a scene runs in: NSC where a contact has rolling or
    spin friction (only NSC has them), SMC for other contact, LIMITS for a
    multibody system with joint limits (NSC, implicit Euler, a cone solver)
    and HHT — the index-3 HHT integrator — for one without either."""
    contacts = scene.get("contacts", [])
    if any(c.get("rolling") or c.get("spin") for c in contacts):
        return "NSC"
    if contacts:
        return "SMC"
    return "LIMITS" if scene.get("limits") else "HHT"


def build(scene):
    """The Chrono system of a scene, its free bodies by name (body, data)
    and its springs (spring data, Chrono element)."""
    contacts = scene.get("contacts", [])
    system_kind = kind(scene)
    if system_kind == "LIMITS":
        system = chrono.ChSystemNSC()
        system.SetSolverType(chrono.ChSolver.Type_APGD)
        solver = system.GetSolver().AsIterative()
        solver.SetMaxIterations(LIMIT_ITERATIONS)
        solver.SetTolerance(1.0e-12)
    elif system_kind == "HHT":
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
            if scene.get("joints"):
                # The joints' constraints solved directly, not iterated.
                system.SetSolver(chrono.ChSolverSparseQR())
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

    for lim in scene.get("limits", []):
        link = joints[lim["joint"]]
        limit = link.LimitZ() if lim["slot"] == "translation" else link.LimitRz()
        # The lock joint measures marker 1 against marker 2, this crate's
        # coordinate turned round: Chrono's upper stop is minus the lower.
        lower = None if lim["upper"] is None else -lim["upper"]
        upper = None if lim["lower"] is None else -lim["lower"]
        limit.SetActive(True)
        # Penalty only: the spring-damper, without the hard constraint.
        limit.SetPenalty(True)
        far = FAR if lim["slot"] == "translation" else math.pi
        limit.SetMin(-far if lower is None else lower - LIMIT_CUSHION)
        limit.SetMax(far if upper is None else upper + LIMIT_CUSHION)
        limit.SetMinCushion(0.0 if lower is None else LIMIT_CUSHION)
        limit.SetMaxCushion(0.0 if upper is None else LIMIT_CUSHION)
        limit.SetSpringCoefficientMin(0.0 if lower is None else lim["stiffness"])
        limit.SetDampingCoefficientMin(0.0 if lower is None else lim["damping"])
        limit.SetSpringCoefficientMax(0.0 if upper is None else lim["stiffness"])
        limit.SetDampingCoefficientMax(0.0 if upper is None else lim["damping"])
        springs.append((dict(lim, kind="limit"), link))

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
        # A cam profile is a 2D path, and so must be what touches it.
        planar = any(g["shape"] == "profile" for g in c["geometries"])
        for g in c["geometries"]:
            # One fixed body per ground geometry: each its own model and margin.
            owner_body = bodies[g["body"]][0] if g["body"] else fixed()
            shape_frame = frame(g)
            if g["shape"] == "profile":
                shape = chrono.ChCollisionShapePath2D(material, profile_path(g["segments"]))
            elif planar and g["shape"] == "sphere":
                # A roller centred in the cam's plane: its disc there.
                shape = chrono.ChCollisionShapePath2D(material, disc_path(0.0, 0.0, g["radius"]))
            elif planar and g["shape"] == "plane":
                # A flat-faced follower: the face across the cam's plane.
                path, shape_frame = face_path(g["position"], g["rotation"])
                shape = chrono.ChCollisionShapePath2D(material, path)
            elif planar:
                raise ValueError(f"a cam profile against a {g['shape']} has no Chrono 2D shape")
            elif g["shape"] == "sphere":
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
            elif g["shape"] == "cylinder":
                # Along its shape frame's Z, as this crate's (unlike the
                # capsule): turned, cylinder_roll would slide and
                # cylinder_slide roll.
                shape = chrono.ChCollisionShapeCylinder(material, g["radius"], 2.0 * g["half_length"])
            elif g["shape"] == "convex":
                points = chrono.vector_ChVector3d()
                for p in g["vertices"]:
                    points.push_back(vec(p))
                shape = chrono.ChCollisionShapeConvexHull(material, points)
            elif g["shape"] == "mesh":
                # A static mesh on a ground body (Bullet's BVH triangle
                # mesh), a moving one on a free body (GImpact).
                mesh = chrono.ChTriangleMeshConnected()
                coords, indices = mesh.GetCoordsVertices(), mesh.GetIndicesVertices()
                for p in g["vertices"]:
                    coords.append(vec(p))
                for t in g["triangles"]:
                    indices.append(chrono.ChVector3i(*t))
                shape = chrono.ChCollisionShapeTriangleMesh(material, mesh, g["body"] is None, False, 0.0)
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
            chrono.ChCollisionModel.SetDefaultSuggestedMargin(SHARP_MARGIN if g["shape"] in ("box", "cylinder", "convex", "mesh") else MARGIN)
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
    joint's relative frame), a limit's overshoot past its stop, or the
    stretch of a point-to-point spring."""
    if data["kind"] in ("joint", "limit"):
        rel = element.GetRelCoordsys()
        if data["slot"] == "translation":
            x = rel.pos.z
        else:
            x = 2.0 * math.atan2(rel.rot.e3, rel.rot.e0)
        if data["kind"] == "limit":
            # This crate's coordinate, and its overshoot past a stop.
            q, lower, upper = -x, data["lower"], data["upper"]
            x = q - upper if upper is not None and q > upper else q - lower if lower is not None and q < lower else 0.0
    else:
        x = element.GetLength() - data["free_length"]
    return 0.5 * data["stiffness"] * x * x


def run(scene, end: float, hout: float) -> dict:
    system, bodies, springs = build(scene)
    system_kind = kind(scene)
    step = {"SMC": STEP, "NSC": NSC_STEP, "HHT": HHT_STEP, "LIMITS": LIMIT_STEP}[system_kind]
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
