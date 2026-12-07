"""Tier C modal reference runner: linearize every exported MJCF modal case
with MuJoCo about its keyframe pose (a static equilibrium) and write
tests/tier_c/modal/<case>.json with the eigenvalues of the linearized
motion. Usage: run_mujoco_modal.py <export dir> <output dir>.

MuJoCo works in its own minimal coordinates (joint space; a ball joint's
tangent is its body-frame rotation vector). The mass matrix is MuJoCo's
(mj_fullM); the stiffness and damping are central differences of its
inverse dynamics, qfrc_inverse = M·qacc + qfrc_bias - qfrc_passive, in
position (through mj_integratePos) and in velocity at qacc = 0. The
eigenvalues of [[0, I], [-M^-1 K, -M^-1 C]] are numpy's (LAPACK)."""

import json
import pathlib
import sys

import mujoco
import numpy as np

STEP = 1e-6


def linearize(xml: pathlib.Path) -> dict:
    model = mujoco.MjModel.from_xml_path(str(xml))
    data = mujoco.MjData(model)
    if model.nkey:
        mujoco.mj_resetDataKeyframe(model, data, 0)
    nv = model.nv
    qpos0 = data.qpos.copy()
    rest = np.zeros(nv)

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

    residual = float(np.max(np.abs(inverse(qpos0, rest)))) if nv else 0.0
    stiffness = np.zeros((nv, nv))
    damping = np.zeros((nv, nv))
    for i in range(nv):
        dq = np.zeros(nv)
        dq[i] = STEP
        stiffness[:, i] = (inverse(moved(dq), rest) - inverse(moved(-dq), rest)) / (2 * STEP)
        damping[:, i] = (inverse(qpos0, dq) - inverse(qpos0, -dq)) / (2 * STEP)
    inverse(qpos0, rest)
    mass = np.zeros((nv, nv))
    mujoco.mj_fullM(model, data, mass)
    state = np.zeros((2 * nv, 2 * nv))
    state[:nv, nv:] = np.eye(nv)
    state[nv:, :nv] = -np.linalg.solve(mass, stiffness)
    state[nv:, nv:] = -np.linalg.solve(mass, damping)
    values = sorted(np.linalg.eigvals(state), key=lambda s: (abs(s), s.real, s.imag))
    return {
        "source": f"MuJoCo {mujoco.__version__} inverse dynamics, central differences {STEP}, numpy {np.__version__} eigvals",
        "residual": residual,
        "eigenvalues": [[float(s.real), float(s.imag)] for s in values],
    }


def main() -> None:
    src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    dst.mkdir(parents=True, exist_ok=True)
    for name in (src / "modal.txt").read_text().split():
        ref = linearize(src / f"{name}.xml")
        (dst / f"{name}.json").write_text(json.dumps(ref) + "\n")
        print(f"wrote {dst / (name + '.json')} ({len(ref['eigenvalues'])} eigenvalues, residual {ref['residual']:.2e})")


if __name__ == "__main__":
    main()
