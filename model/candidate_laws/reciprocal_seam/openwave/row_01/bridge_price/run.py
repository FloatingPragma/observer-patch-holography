"""Rebuild the stationary bridge comparisons using the material words as tags."""

from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json

from mpmath import mp
import numpy as np

from model.candidate_laws.reciprocal_seam import electric

HERE = Path(__file__).resolve().parent
SPHERE = HERE.parents[2] / "runs/level3-seed2026120113.npz"
MANIFEST = "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
SPHERE_HASH = "61bfc1810eefd91ab2fdd49aaba7e90a5ba15c5ad3598ba4e42c86052848d130"
UNIT = 10**13
MODES = ("native", "echo", "action")


def geometry():
    assert sha256(SPHERE.read_bytes()).hexdigest() == SPHERE_HASH
    with np.load(SPHERE, allow_pickle=False) as d:
        graph, r = d["neighbors"], d["primary_rows"]
    neighbors = [
        {int(j) for j, b in zip(row, receipts[4:7], strict=True) if b >> 4 != 3}
        for row, receipts in zip(graph, r, strict=True)
    ]
    assert all(i in neighbors[j] for i, group in enumerate(neighbors) for j in group)
    for x, group in enumerate(neighbors):
        for s, y in enumerate(graph[x]):
            y = int(y)
            if r[x, 4 + s] >> 4 != 1:
                continue
            inner, outer = sorted(group - {y}), sorted(neighbors[y] - {x})
            if (
                len(inner) != 2
                or len(outer) != 2
                or any(neighbors[z] != {x} for z in inner)
            ):
                continue
            assert {r[x, 0], r[y, 0]} == {0, 2} and r[x, 3] == s
            assert int(graph[y, r[y, 3]]) == x
            yield dict(contact=[x, y], inner=inner, outer=outer, left=3 * int(r[x, 0]))


def apparatus(left, inside, t, sign, divisor, background=0):
    q = [0, 1, 1, 1, -3 * t, -3 * (1 - t), -3]
    terms = electric.repair_terms(left, 6 - left)

    def key(term):
        return term.right if left else term.left

    indices = [0]
    amps = [mp.mpf(0)]
    for label in (4, 5):
        hits = [z for z in terms if key(z) == label]
        assert len(hits) == 2 and {z.collar[0] for z in hits} == {0, 1}
        assert hits[0].amplitude == hits[1].amplitude
        assert abs(2 * hits[0].amplitude) == 1
        indices.append(hits[0].left)
        amps.append(mp.sign(int(2 * hits[0].amplitude)) / mp.sqrt(2))
    indices[0] = left
    psi = mp.matrix(amps)
    blank = mp.matrix([1, 0, 0])
    # Exchange blank with the signed birth. The remaining word has eigenvalue sign.
    J = (
        psi * blank.T
        + blank * psi.T
        + sign * (mp.eye(3) - psi * psi.T - blank * blank.T)
    )
    fields = [q[j] + q[inside] + mp.mpf(background) for j in indices]
    shift = q[5 if inside == 1 else 1] - q[inside]
    costs = [((f + shift) ** 2 - f**2) / mp.mpf(18) for f in fields]
    D = mp.diag([mp.exp(-mp.j * f * f / divisor) for f in fields])
    pulses = [
        mp.diag([mp.exp(-mp.j * ((f + q[i]) ** 2 - f**2) / divisor) for f in fields])
        for i in (0, 1, 5)
    ]
    return psi, J, D, costs, pulses


def pack(x):
    return int(mp.nint(mp.re(x) * UNIT))


def trial(contact, inside, dwell, changed, t="0", background=0):
    psi, J, D, w, kicks = apparatus(
        contact["left"],
        inside,
        mp.mpf(t),
        -1 if changed == "echo" else 1,
        216 if changed == "action" else 108,
        background,
    )
    U = J * D**dwell
    jump = [pack(1 - abs((U**k)[2, 2]) ** 2) for k in (1, 2, 3)]
    weight = mp.mpf(jump[0]) / (4 * jump[0] - jump[1])
    assert 0 < weight < mp.mpf("0.5")
    out = {
        **contact,
        "inside": inside,
        "dwell": dwell,
        "changed": changed,
        "jump": jump,
    }
    rho = mp.zeros(3)
    for p in (weight, 1 - 2 * weight, weight):
        rho += p * (psi * psi.H)
        psi = U * psi
    wait = U**96

    def reading(state):
        probs = [mp.re(state[i, i]) for i in range(3)]
        assert abs(sum(probs) - 1) < mp.power(10, 10 - mp.dps)
        return [pack(probs[1]), pack(probs[2]), pack(mp.fdot(probs, w))]

    for tag, age in [("base", 0), ("late", 7)]:
        at = U**age
        start = at * rho * at.H
        bank = [reading(start)]
        for kick in kicks:
            finish = wait * kick
            bank.append(reading(finish * start * finish.H))
        out[tag] = bank
    return out


def acquire(precision=50):
    with mp.workdps(precision):
        contacts = list(geometry())
        assert [x["contact"] for x in contacts] == [[100, 103], [726, 1049]]
        rows = [trial(*args) for args in product(contacts, (0, 1, 5), (1, 12), MODES)]
        controls = [
            dict(split=t, **trial(contacts[1], 0, 1, "native", t))
            for t in ("1/2", "1/4", "1/3", "-1/2", "1")
        ]
        return dict(
            manifest=MANIFEST,
            sphere=SPHERE_HASH,
            unit=UNIT,
            reports=["start", "unforced", "colour", "lower"],
            readings=["U_probability", "L_probability", "visitor_price"],
            rows=rows,
            controls=controls,
        )


def compare(data, path):
    other = json.loads(path.read_text())
    assert all(data[k] == other[k] for k in ["manifest", "sphere", "unit"])
    errors = []
    for r, s in zip(data["rows"], other["rows"], strict=True):
        assert all(
            r[k] == s[k]
            for k in ("contact", "inner", "outer", "inside", "dwell", "changed")
        )
        errors.extend(abs(x - y) for x, y in zip(r["jump"], s["jump"], strict=True))
        for tag in ("base", "late"):
            bank = s[tag]
            controls = [[*bank["charges"][1:], bank["prices"][0][0]]]
            controls.extend(
                [
                    [*p[1:], prices[-1]]
                    for p, prices in zip(bank["closing"], bank["prices"], strict=True)
                ]
            )
            errors.extend(
                abs(x - y)
                for a, b in zip(r[tag], controls, strict=True)
                for x, y in zip(a, b, strict=True)
            )
    return len(errors), max(errors)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--peer", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if args.manifest:
        assert sha256(args.manifest.read_bytes()).hexdigest() == MANIFEST
        m = json.loads(args.manifest.read_bytes())
        assert m["release"] == "20261203-electric-seams-v1"
        assert m["files"]["level3/" + SPHERE.name]["sha256"] == SPHERE_HASH
    data = acquire()
    if args.peer:
        count, worst = compare(data, args.peer)
        print("Compared", count, "values. Peak difference in last-place units:", worst)
    path = HERE / "readings.json"
    text = json.dumps(data, indent=2) + "\n"
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text() == text


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
