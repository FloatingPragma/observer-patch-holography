"""Compare the compensated probe and the independently constructed twelve-port current."""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import subprocess

import numpy as np
import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.blind_spectroscopy import phase_access
from model.experiments.joined_seam import current_epoch
from ..charged_tags import columns as instrument
from ..charged_tags.measure import check_equal, encode, rounded, same

HERE = Path(__file__).resolve().parent
LOCK = {
    HERE / "DESIGN.md": "a7931fd1fcde2ae6488ab157ba0adfdfd8e3e7373c2c61226b4bab5290d542e7",
    Path(phase_access.__file__): "30a36f33c6bee1cb997c2dc382de96ee25d42d46c9ee9635d66cf0e59d836668",
    Path(current_epoch.__file__): "e84de46ad683e722cade9bac1bf97a3ac47f719b0994b022da370e11850b981d",
    instrument.HERE/"columns.json": "de1a329310da80a6ae8880dc8835087a47ec48a875fe7d1699b08eaf4718c1d7",
}
V, U, L, D = 0, 4, 5, 6


def native(collider):
    instrument.check_inputs(collider)
    for path, expected in LOCK.items():
        assert sha256(path.read_bytes()).hexdigest() == expected
    columns = json.loads((instrument.HERE/"columns.json").read_text())
    request = dict(columns=columns, tracks=instrument.PREREG["tracks"])
    raw = subprocess.run(["node", str(collider/"tools/signed-neutral.mjs")], check=True,
                         input=json.dumps(request), text=True, stdout=subprocess.PIPE)
    return json.loads(raw.stdout)


def masks(receipt):
    """Select by the two probe readings. No inspection of the incoming signal label."""
    effects = {s: sp.zeros(7) for s in (-1, 1)}
    assert {(r["probe"], r["stock"]) for r in receipt["sharp"]} == set(
        (p, i) for p in (U, L) for i in range(7))
    assert len(receipt["sharp"]) == 14
    for r in receipt["sharp"]:
        i, p = r["stock"], r["probe"]
        order, readings = r["term"], r["report"]
        step = swap_term(i, p)
        assert (order["left"], order["right"], order["changeThirds"], order["amplitudeHalves"]) == (
            step.left, step.right, step.flux, 2*step.amplitude)
        def local(j):
            return [int(j != V)+int(j == D), CHARGE_THIRDS[j]]
        assert readings["input"] == local(p) and readings["target"] == local(i)
        assert readings["output"] == local(step.right) and readings["daughter"] == local(step.left)
        tag = (tuple(readings["input"]), tuple(readings["output"]))
        sign = {((1, -3), (1, 0)): -1, ((1, 0), (1, -3)): 1}.get(tag, 0)
        assert sign == readings["sign"]
        if sign:
            assert step.flux == 3*sign
            effects[sign][step.left, i] = step.amplitude
    first, back = receipt["paired"]
    assert first["incoming"] == [U, L] and back["incoming"] == [L, U]
    assert first["link"] == back["link"]+3 == -back["opposite"]
    assert first["opposite"] == -back["link"]
    return effects[-1], effects[1]


def exact_frame(lower, raise_):
    """Unnormalized frame sums in Q(sqrt(5)), before the common lengths cancel."""
    v, w = current_epoch.oriented_cell_frames()
    def n(f):
        return sp.expand(f[:, 0].dot(f[:, 0]))

    zero = sp.zeros(3, 1)
    for frame in (v, w):
        assert (frame*sp.ones(12, 1)).expand() == zero
        assert (frame*frame.T - 4*n(frame)*sp.eye(3)).expand() == sp.zeros(3)
        assert all(sp.expand(frame[:, i].dot(frame[:, i])-n(frame)) == 0 for i in range(12))
    assert (w*v.T).expand() == sp.zeros(3)
    for axis in range(3):
        # This is the symmetric colour part. The cross product is linear in v.
        assert sum((w[axis, k]*v[:, k]*v[:, k].T for k in range(12)), sp.zeros(3)).expand() == sp.zeros(3)
    tx, ty, tz = [sp.diag(0, sp.zeros(3), sigma/2, 0) for sigma in current_epoch.PAULI]
    assert lower == tx-sp.I*ty and raise_ == tx+sp.I*ty
    assert raise_ == lower.adjoint()
    assert raise_*lower-lower*raise_ == 2*tz
    charge = sp.diag(*CHARGE_THIRDS)/3
    assert charge*lower-lower*charge == -lower and charge*raise_-raise_*charge == raise_
    casimir = tx**2+ty**2+tz**2
    assert casimir == 3*(raise_*lower+lower*raise_)/4
    return dict(units="Whole charge. The two probe effects fix the unit transition.",
                t3=[str(a) for a in tz.diagonal()], hypercharge=[str(a) for a in (charge-tz).diagonal()],
                casimir=[str(a) for a in casimir.diagonal()],
                negative=[int(a) for a in (raise_*lower).diagonal()],
                positive=[int(a) for a in (lower*raise_).diagonal()])


def arm_read(a, mark=1):
    """The swapped word has unit reference amplitude. Keep opposite flags and wrong word."""
    readings = []
    for z in (1, 1j, -1, -1j):
        overlap = mark * (z*a).real
        yes = (1+abs(a)**2+2*overlap)/4
        no = (1+abs(a)**2-2*overlap)/4
        other = (1-abs(a)**2)/2
        assert min(yes, no, other) > -1e-12
        same(yes+no+other, 1, "both link alternatives")
        readings.append([yes, no, other])
    x, y = (r[0]-r[1] for r in readings[:2])
    inferred = x-1j*y
    # The two unused phases exchange the first two flags. This check permits dephasing.
    for j in range(2):
        same(readings[j+2], [readings[j][1], readings[j][0], readings[j][2]], "reserve")
    return readings, inferred


def response(lower, raise_):
    frames = tuple(np.array(m.evalf(), float).T for m in current_epoch.oriented_cell_frames())
    frames = tuple(f/np.linalg.norm(f, axis=1)[:, None] for f in frames)
    turns = phase_access.port_pulses(frames)
    generators, measured, audit, copied = [], [], [], []
    for k in range(12):
        arms = []
        for sign in (1, -1):
            colour, weak = turns[k, sign]
            block = np.zeros((7, 7), complex)
            block[0, 0], block[D, D] = 1, np.linalg.det(weak)
            block[1:4, 1:4], block[4:6, 4:6] = colour, weak
            same(block.conj().T @ block, np.eye(7), "turn unitarity")
            arms.append(block)
            readings = []
            for i, j in ((0, 1), (1, 0)):
                a = weak[j, i]
                record, amplitude = arm_read(a)
                dark, erased = arm_read(a, 0)
                same(amplitude, a, "complex amplitude")
                same(erased, 0, "arm record")
                same(np.array(record)[:, 2], np.array(dark)[:, 2], "recorded pulse strength")
                readings.append(record)
                copied.append(max(abs(np.array(record)[:, 0]-np.array(dark)[:, 0])))
                audit.append(dict(port=k, turn=sign, pair=i, outcomes=record))
            # Recover just the two charge-changing matrix elements from comparison counts.
            recovered = np.zeros((7, 7), complex)
            for r, i, j in zip(readings, (U, L), (L, U)):
                recovered[j, i] = r[0][0]-r[0][1]-1j*(r[1][0]-r[1][1])
            measured.append(recovered)
        generators.append((arms[0]-arms[1])/(2j*np.sin(pi/6)))
    # Compare all seven columns first and the independently read transitions second.
    def project(mats, direction):
        ax = -np.einsum("pa,pij->aij", frames[1], mats)/4
        return ax[0]+1j*direction*ax[1]
    extracted = (np.array(measured[::2])-measured[1::2])/(2j*np.sin(pi/6))
    for sign, expected in ((-1, lower), (1, raise_)):
        target = np.array(expected, complex)
        same(project(generators, sign), target, "complete direction")
        same(project(extracted, sign), target, "read transitions")
    # Positive controls. Transposing the convention swaps the selected effects.
    discrepancy = np.max(abs(project(extracted, 1)-np.array(lower, complex)))
    same(discrepancy, 1, "reflected axis")
    assert min(copied) > .001
    return dict(orders="Pair 0 has an occupied neutral target and negative probe. Pair 1 reverses them.",
                outcomes="Quarter phases 0,1,2,3. Each entry gives bright, dark and no conversion.",
                records=audit, reserved_probabilities=6*len(audit),
                max_change_for_each_arm_copy=[min(copied), max(copied)],
                reflected_y_max_matrix_change=discrepancy)


def controls(bank):
    expected = {"one": (-1, 0), "vacant": (0, 0), "missed": (0, 0),
                "compensatedLower": (0, 1), "compensatedDouble": (0, 0), "spectators": (-1, 0)}
    for key, pair in expected.items():
        assert tuple(m["sign"] for m in bank[key]) == pair
    for a, b in zip(bank["one"], bank["spectators"]):
        assert all(a[k] == b[k] for k in a if k not in ("occupancy", "spectator"))
        assert (a["occupancy"], b["occupancy"], a["spectator"], b["spectator"]) == (1, 5, 0, -3)
    assert bank["one"][0]["final"] == bank["vacant"][0]["final"] == -3
    assert bank["compensatedLower"][1]["final"] == bank["compensatedDouble"][1]["final"] == 3
    assert bank["missed"][0]["occupancy"] == bank["one"][0]["occupancy"]


def calculate(data):
    if not __debug__:
        raise RuntimeError("Checks require Python assertions")
    small, large = [data[key] for key in ("level1", "level202-r3000")]
    for name, receipt in data.items():
        track = instrument.PREREG["tracks"][name]
        assert receipt["receiver"] == track["rim"][-1] and receipt["probe"] == track["right"][0]
        controls(receipt["controls"])
    lower, raise_ = masks(small)
    assert masks(large) == (lower, raise_)
    for key in ("controls", "sharp", "paired", "colourOrders"):
        assert small[key] == large[key]
    return rounded(dict(native=data, effective=exact_frame(lower, raise_), phase=response(lower, raise_)))


def verify_backend(collider, receipt):
    frames = [np.array(m.evalf(), float).T for m in current_epoch.oriented_cell_frames()]
    frames = [f/np.linalg.norm(f, axis=1)[:, None] for f in frames]
    turns = phase_access.port_pulses(frames)
    tape = [np.ascontiguousarray(turns[k, s][1]).view(float).ravel().tolist()
            for k in range(12) for s in (1, -1)]
    records = subprocess.run(["node", str(collider/"tools/signed-turns.mjs")], check=True,
                             input=json.dumps(tape), text=True, stdout=subprocess.PIPE)
    same(json.loads(records.stdout), np.array([r["outcomes"] for r in receipt["phase"]["records"]]),
         "coherent WASM comparison")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--save", action="store_true")
    parser.add_argument("--collider", type=Path, default=instrument.COLLIDER)
    args = parser.parse_args()
    receipt = calculate(native(args.collider))
    verify_backend(args.collider, receipt)
    receipt["source_sha256"] = {name: instrument.digest(args.collider/name) for name in
                                ("docs/LSS/signed-neutral.js", "tools/signed-neutral.mjs",
                                 "tools/signed-turns.mjs", "docs/LSS/work-bay-runtime.js")}
    receipt["release"] = instrument.PREREG["release"]
    receipt["tracks"] = instrument.PREREG["tracks"]
    path = HERE/"readings.json"
    if args.save:
        with path.open("x") as stream:
            stream.write(encode(receipt))
    else:
        check_equal(receipt, json.loads(path.read_text()))
    print("Signed probe", instrument.digest(path))
    print("Occupied neutral", receipt["effective"]["negative"])
    print("Held probability entries", receipt["phase"]["reserved_probabilities"])
    print("Range of peak visibility changes", receipt["phase"]["max_change_for_each_arm_copy"])


if __name__ == "__main__":
    main()
