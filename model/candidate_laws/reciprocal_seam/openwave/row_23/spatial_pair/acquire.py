"""Balanced sharp controls and untouched strict pairs on the full Level 1 sphere."""

import argparse
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "pair_response"

# The standalone replay also runs from this directory, outside the model package.
# Resolve the sibling by path so another experiment's bare "measure" cannot win.
_spec = spec_from_file_location("spatial_pair_measure", PAIR / "measure.py")
measure = module_from_spec(_spec)
_spec.loader.exec_module(measure)

N = 11
DIV = 10**12


def counts(x):
    return np.rint(np.asarray(x) * DIV).astype(np.int64).tolist()


def state(inst, base, bits):
    """Free propagation in the dressed coordinates. Include the static prepared field."""
    f = inst.f
    gradient = base + inst.coulomb @ bits
    amp = inst.alpha @ bits
    rotation = np.exp(-1j * N * f.phi)
    phase = -N * f.h * (gradient @ gradient) / (2 * measure.KAPPA) + np.sum(
        rotation.imag * abs(amp) ** 2
    )
    v = (rotation - 1) * amp
    return np.exp(1j * phase), v


class Run:
    def __init__(self, inst, controls, absent=None):
        self.inst = inst
        f = inst.f
        self.active = [i for i in range(3) if i != absent]
        charge = np.zeros(f.chart.V)
        for i in self.active:
            charge[inst.pairs[i]["double_owner"]] = -3
            charge[controls[i]] = 1
        assert sum(charge) == 0
        self.base = f.Gm @ f.potential(charge)
        assert max(abs(f.Gm.T @ self.base - charge)) < 1e-10
        self.states = {}
        self.electrics = {}
        lift = (f.C @ (f.U / f.sA[:, None])) * np.sqrt(measure.KAPPA / (2 * f.Om))
        for w in product((0, 1), repeat=3):
            if absent is not None and w[absent]:
                continue
            c, v = state(inst, self.base, w)
            self.states[w] = (c, v)
            initial = self.base + inst.kicks @ w
            # Electric quadrature in each actual word, checked against the
            # plain recurrence, including all unobserved optical modes.
            e = initial + 2 * lift @ v.real
            direct = f.classical(initial, N)[1][0]
            assert max(abs(e - direct)) < 1e-10
            self.electrics[w] = e

    @staticmethod
    def keep(w, filter_by):
        return filter_by is None or w[filter_by[0]] == filter_by[1]

    def signed(self, filter_by):
        rows = [v for w, v in self.electrics.items() if self.keep(w, filter_by)]
        return counts(np.mean(rows, axis=0))

    def hit(self, j, filter_by):
        z = []
        for w, v in self.states.items():
            if w[j] or not self.keep(w, filter_by):
                continue
            other = list(w)
            other[j] = 1
            z.append(self.inst.inner(self.states[tuple(other)], v))
        return measure.detector(sum(z) / len(z))

    def view(self, i, word=None):
        filt = None if word is None else (i, word)
        return dict(
            signed=self.signed(filt),
            outside=[self.hit(j, filt) if i != j else None for j in range(3)],
        )


def collect(ldc, manifest):
    f, pairs, source = measure.preparation(ldc, manifest)
    prior = json.loads((PAIR / "readings.json").read_text())
    assert all(prior[k] == v for k, v in json.loads(json.dumps(source)).items())
    inst = measure.Instrument(f, pairs)
    assert all(
        p["double_owner"] == p["owners"][0] and p["displacement"] == 3 for p in pairs
    )
    # Count both private coin signs on the actual strict columns.
    outcomes = []
    for p in pairs:
        terms = source["strict_columns"][p["orientation"]]["terms"]
        law = {k: 0 for k in (0, 1)}
        for t in terms:
            a, b = t["chargeThirds"]
            which = int(b == -3)
            assert (a, b) == ((-3, 0), (0, -3))[which]
            assert a + 3 == t["changeThirds"]
            law[which] += (t["amplitudeHalves"] / 2) ** 2
        assert law == {0: 0.5, 1: 0.5}
        outcomes.append(
            dict(
                owners=list(p["owners"]),
                rank=p["rank"],
                seam=p["seam"],
                position=counts(list(law.values())),
            )
        )
    spare = [i for i in range(f.chart.V) if all(i not in p["owners"] for p in pairs)]
    banks = []
    for address_order in (spare, spare[::-1]):
        controls = [address_order[k : k + 3] for k in (0, 3, 6)]
        all_three = Run(inst, controls)
        experiments = []
        for i in range(3):
            withheld = Run(inst, controls, i)
            U = all_three.view(i)
            sharp = [all_three.view(i, j) for j in (0, 1)]
            assert (
                max(
                    abs(
                        2 * np.array(U["signed"])
                        - np.sum([v["signed"] for v in sharp], axis=0)
                    )
                )
                <= 2
            )
            # A private marker is orthogonal only on the target. It
            # deletes the target phase, leaving every exterior trace term.
            z = all_three.hit(i, None)
            assert abs(complex(*(2 * x / DIV - 1 for x in z))) > 0.8
            experiments.append(
                dict(untagged=U, sharp=sharp, removed=withheld.view(i), target_hit=z)
            )
        banks.append(dict(compensators=controls, targets=experiments))
    return dict(
        source_sha256=measure.sha(PAIR / "readings.json"),
        manifest_sha256=source["manifest_sha256"],
        design_sha256=measure.sha(HERE / "DESIGN.md"),
        divisions=DIV,
        wait=N,
        seams=np.asarray(f.chart.seams).tolist(),
        targets=outcomes,
        banks=banks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = collect(args.ldc.resolve(), None if args.archive_only else args.manifest)
    path = HERE / "records.json"
    if args.write:
        with path.open("x") as f:
            json.dump(data, f, separators=(",", ":"))
            f.write("\n")
    elif json.loads(path.read_text()) != data:
        raise SystemExit("Spatial observations differ")
    print("Replayed three untouched sources and the two exterior readings of each.")
