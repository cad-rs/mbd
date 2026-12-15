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
each input joint's degree of freedom to each output joint's coordinate."""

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


def main() -> None:
    src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    dst.mkdir(parents=True, exist_ok=True)
    for name in (src / "modal.txt").read_text().split():
        ref = linearize(src / f"{name}.xml")
        (dst / f"{name}.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.json')} ({len(ref['eigenvalues'])} eigenvalues, residual {ref['residual']:.2e})")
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
