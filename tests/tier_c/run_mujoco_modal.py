"""Tier C modal reference runner: linearize every exported MJCF modal case
with MuJoCo about its keyframe pose (a static equilibrium) and write
tests/tier_c/modal/<case>.json with the eigenvalues of the linearized
motion. Usage: run_mujoco_modal.py <export dir> <output dir>.

MuJoCo works in its own minimal coordinates (joint space; a ball joint's
tangent is its body-frame rotation vector). The mass matrix is MuJoCo's
(mj_fullM); the stiffness and damping are central differences of its
inverse dynamics, qfrc_inverse = M·qacc + qfrc_bias - qfrc_passive, in
position (through mj_integratePos) and in velocity at qacc = 0. The
eigenvalues of [[0, I], [-M^-1 K, -M^-1 C]] are numpy's (LAPACK).

The plant cases listed in <export dir>/plant.txt (name, modal case, input
joints, output joints, frequencies) take the same linearization and write
tests/tier_c/modal/<name>.json with its frequency response, a unit force on
each input joint's degree of freedom to each output joint's coordinate.

Each modal case also writes tests/tier_c/modal/<case>.energy.json, its
modes' energy distribution (see energy())."""

import json
import pathlib
import sys

import mujoco
import numpy as np

STEP = 1e-6


def linearized(xml: pathlib.Path, spin: dict = None):
    """MuJoCo's model of a case and its linearization about the keyframe
    pose, at rest or with the joints of `spin` turning at their rates (a
    steady motion): the inverse-dynamics residual there, M, and the
    first-order form [[0, I], [-M^-1 K, -M^-1 C]]."""
    model = mujoco.MjModel.from_xml_path(str(xml))
    data = mujoco.MjData(model)
    if model.nkey:
        mujoco.mj_resetDataKeyframe(model, data, 0)
    nv = model.nv
    qpos0 = data.qpos.copy()
    qvel0 = np.zeros(nv)
    for name, rate in (spin or {}).items():
        qvel0[int(model.jnt_dofadr[model.joint(name).id])] = rate

    def inverse(qpos: np.ndarray, qvel: np.ndarray) -> np.ndarray:
        data.qpos[:] = qpos
        data.qvel[:] = qvel
        data.qacc[:] = 0.0
        mujoco.mj_inverse(model, data)
        return data.qfrc_inverse.copy()

    def moved(dq: np.ndarray) -> np.ndarray:
        q = qpos0.copy()
        mujoco.mj_integratePos(model, q, dq, 1.0)
        return q

    residual = float(np.max(np.abs(inverse(qpos0, qvel0)))) if nv else 0.0
    stiffness = np.zeros((nv, nv))
    damping = np.zeros((nv, nv))
    for i in range(nv):
        dq = np.zeros(nv)
        dq[i] = STEP
        stiffness[:, i] = (inverse(moved(dq), qvel0) - inverse(moved(-dq), qvel0)) / (2 * STEP)
        damping[:, i] = (inverse(qpos0, qvel0 + dq) - inverse(qpos0, qvel0 - dq)) / (2 * STEP)
    inverse(qpos0, qvel0)
    mass = np.zeros((nv, nv))
    mujoco.mj_fullM(model, data, mass)
    state = np.zeros((2 * nv, 2 * nv))
    state[:nv, nv:] = np.eye(nv)
    state[nv:, :nv] = -np.linalg.solve(mass, stiffness)
    state[nv:, nv:] = -np.linalg.solve(mass, damping)
    return model, residual, mass, state


def linearize(xml: pathlib.Path) -> dict:
    _, residual, _, state = linearized(xml)
    values = sorted(np.linalg.eigvals(state), key=lambda s: (abs(s), s.real, s.imag))
    return {
        "source": f"MuJoCo {mujoco.__version__} inverse dynamics, central differences {STEP}, numpy {np.__version__} eigvals",
        "residual": residual,
        "eigenvalues": [[float(s.real), float(s.imag)] for s in values],
    }


def plant(xml: pathlib.Path, inputs: list, outputs: list, frequencies: list, spin: dict) -> dict:
    """The frequency response C (i w I - A)^-1 B of the linearization, from
    a unit generalized force on each input joint's degree of freedom to each
    output joint's coordinate (scalar joints: hinges and slides). In minimal
    coordinates a spinning joint's angle is cyclic, so a steady spin is a
    steady state here."""
    model, residual, mass, state = linearized(xml, spin)
    nv = model.nv
    dof = lambda name: int(model.jnt_dofadr[model.joint(name).id])
    b = np.zeros((2 * nv, len(inputs)))
    for j, name in enumerate(inputs):
        force = np.zeros(nv)
        force[dof(name)] = 1.0
        b[nv:, j] = np.linalg.solve(mass, force)
    c = np.zeros((len(outputs), 2 * nv))
    for k, name in enumerate(outputs):
        c[k, dof(name)] = 1.0
    response = []
    for w in frequencies:
        g = c @ np.linalg.solve(1j * w * np.eye(2 * nv) - state, b)
        response.append([[[float(x.real), float(x.imag)] for x in row] for row in g])
    return {
        "source": f"MuJoCo {mujoco.__version__} inverse dynamics, central differences {STEP}, numpy {np.__version__} solve",
        "residual": residual,
        "frequencies": frequencies,
        "response": response,
    }


def energy(xml: pathlib.Path) -> dict:
    """Each mode's energy distribution, in MuJoCo's own coordinates: per
    body its share of the kinetic energy (its centre of mass's motion along
    world x, y, z, and its turn with the world-frame inertia: xx, yy, zz,
    xy, xz, yz); per load (gravity, each joint's spring) its share of the
    strain energy; per joint damper its share of the energy dissipated.

    A load's strain is the second derivative of its potential along the
    mode taken along the coasting motion: -u . dQ/de along mj_integratePos
    (a curve of constant qvel), less Q . qacc, with qacc the acceleration
    the mode's velocity alone gives (-M^-1 times the velocity part of
    qfrc_bias). Real and imaginary parts add. Modes at 0 Hz are left out."""
    model, _, mass, state = linearized(xml)
    data = mujoco.MjData(model)
    if model.nkey:
        mujoco.mj_resetDataKeyframe(model, data, 0)
    nv = model.nv
    qpos0 = data.qpos.copy()
    zero = np.zeros(nv)

    def at(qpos: np.ndarray, qvel: np.ndarray):
        data.qpos[:] = qpos
        data.qvel[:] = qvel
        data.qacc[:] = 0.0
        mujoco.mj_forward(model, data)
        return data

    def moved(u: np.ndarray, h: float) -> np.ndarray:
        q = qpos0.copy()
        mujoco.mj_integratePos(model, q, u, h)
        return q

    def alone(arrays: list, keep: tuple, field: str):
        """The load `field` with every coefficient in `arrays` zeroed but
        the one `keep` names (array, index): one spring or damper on its
        own, as MuJoCo computes it."""

        def load(qpos: np.ndarray, qvel: np.ndarray) -> np.ndarray:
            saved = [a.copy() for a in arrays]
            for a in arrays:
                a[:] = 0.0
            keep[0][keep[1]] = saved[[a is keep[0] for a in arrays].index(True)][keep[1]]
            out = getattr(at(qpos, qvel), field).copy()
            for a, s in zip(arrays, saved):
                a[:] = s
            return out

        return load

    springs = [model.jnt_stiffness, model.tendon_stiffness]
    damping = [model.dof_damping, model.tendon_damping]
    loads = []
    if np.any(model.opt.gravity):
        loads.append(("gravity", lambda qpos, qvel: -at(qpos, zero).qfrc_bias.copy()))
    for j in range(model.njnt):
        if model.jnt_stiffness[j] > 0:
            loads.append((model.joint(j).name, alone(springs, (model.jnt_stiffness, j), "qfrc_spring")))
    for t in range(model.ntendon):
        if model.tendon_stiffness[t] > 0:
            loads.append((model.tendon(t).name, alone(springs, (model.tendon_stiffness, t), "qfrc_spring")))
    dampers = []
    for j in range(model.njnt):
        dofs = range(int(model.jnt_dofadr[j]), int(model.jnt_dofadr[j]) + (3 if model.jnt_type[j] == mujoco.mjtJoint.mjJNT_BALL else 1))
        for dof in dofs:
            if model.dof_damping[dof] > 0:
                assert len(dofs) == 1, "dampers on hinges and slides only"
                dampers.append((model.joint(j).name, alone(damping, (model.dof_damping, dof), "qfrc_damper")))
    for t in range(model.ntendon):
        if model.tendon_damping[t] > 0:
            dampers.append((model.tendon(t).name, alone(damping, (model.tendon_damping, t), "qfrc_damper")))
    still = at(qpos0, zero).qfrc_bias.copy()
    held = [load(qpos0, zero) for _, load in loads]

    def strain(u: np.ndarray) -> list:
        coast = -np.linalg.solve(mass, at(qpos0, u).qfrc_bias - still)
        return [
            -u @ (load(moved(u, STEP), zero) - load(moved(u, -STEP), zero)) / (2 * STEP) - q0 @ coast
            for (_, load), q0 in zip(loads, held)
        ]

    def spent(u: np.ndarray) -> list:
        return [-u @ (load(qpos0, STEP * u) - load(qpos0, -STEP * u)) / (2 * STEP) for _, load in dampers]

    at(qpos0, zero)
    bodies = []
    for b in range(1, model.nbody):
        if model.body_mass[b] <= 0:
            continue
        jacp, jacr = np.zeros((3, nv)), np.zeros((3, nv))
        mujoco.mj_jacBodyCom(model, data, jacp, jacr, b)
        frame = data.ximat[b].reshape(3, 3)
        inertia = frame @ np.diag(model.body_inertia[b]) @ frame.T
        bodies.append((model.body(b).name, float(model.body_mass[b]), jacp, jacr, inertia))

    values, vectors = np.linalg.eig(state)
    largest = max(abs(values))
    modes = []
    order = sorted(range(len(values)), key=lambda k: (abs(values[k]), values[k].real, values[k].imag))
    for k in order:
        s = values[k]
        if s.imag < 0 or abs(s) <= 1e-6 * largest:
            continue
        shape = vectors[:nv, k]
        kinetic = {}
        stored = np.zeros(len(loads))
        dissipated = np.zeros(len(dampers))
        for part in (shape.real, shape.imag):
            norm = np.linalg.norm(part)
            if norm == 0:
                continue
            u = part / norm
            stored += norm * norm * np.array(strain(u))
            dissipated += norm * norm * np.array(spent(u))
            for name, m, jacp, jacr, inertia in bodies:
                v, w = jacp @ part, jacr @ part
                share = kinetic.setdefault(name, np.zeros(9))
                share[:3] += m * v * v
                share[3:] += [
                    inertia[0, 0] * w[0] * w[0],
                    inertia[1, 1] * w[1] * w[1],
                    inertia[2, 2] * w[2] * w[2],
                    2 * inertia[0, 1] * w[0] * w[1],
                    2 * inertia[0, 2] * w[0] * w[2],
                    2 * inertia[1, 2] * w[1] * w[2],
                ]
        total = sum(v.sum() for v in kinetic.values())

        def shares(parts: np.ndarray, names: list, floor: float):
            if len(parts) == 0 or np.abs(parts).sum() <= floor:
                return None
            return {name: float(v / parts.sum()) for name, v in zip(names, parts)}

        modes.append(
            {
                "eigenvalue": [float(s.real), float(s.imag)],
                "kinetic": {
                    name: {
                        "total": float(v.sum() / total),
                        "translation": [float(x / total) for x in v[:3]],
                        "rotation": [float(x / total) for x in v[3:]],
                    }
                    for name, v in kinetic.items()
                },
                "strain": shares(stored, [n for n, _ in loads], 1e-9 * total * abs(s) ** 2),
                "dissipation": shares(dissipated, [n for n, _ in dampers], 1e-9 * total * abs(s)),
            }
        )
    return {
        "source": f"MuJoCo {mujoco.__version__} inverse dynamics and qfrc_spring / qfrc_damper / qfrc_bias, central differences {STEP}, numpy {np.__version__} eig",
        "modes": modes,
    }


def main() -> None:
    src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    dst.mkdir(parents=True, exist_ok=True)
    for name in (src / "modal.txt").read_text().split():
        ref = linearize(src / f"{name}.xml")
        (dst / f"{name}.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.json')} ({len(ref['eigenvalues'])} eigenvalues, residual {ref['residual']:.2e})")
        ref = energy(src / f"{name}.xml")
        (dst / f"{name}.energy.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.energy.json')} ({len(ref['modes'])} modes)")
    plants = src / "plant.txt"
    for line in plants.read_text().splitlines() if plants.exists() else []:
        name, case, inputs, outputs, frequencies, spin = line.split()
        spins = {} if spin == "-" else {k: float(v) for k, v in (s.split("=") for s in spin.split(","))}
        ref = plant(
            src / f"{case}.xml", inputs.split(","), outputs.split(","), [float(w) for w in frequencies.split(",")], spins
        )
        (dst / f"{name}.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.json')} ({len(ref['frequencies'])} frequencies)")


if __name__ == "__main__":
    main()
