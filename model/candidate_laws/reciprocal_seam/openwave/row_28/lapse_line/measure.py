"""Matched current crossings and independent elapsed hand readings on Level 202."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_27.charged_wave_ranging import clock_reader as hand
from ..central_capacity import measure as base
from .read import analyze, first, require, PORTS, SEED, WAIT, UNIT, BANKS

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
LDC = HERE.parents[6] / "large-defect-collider"
PRIOR = HERE.parent / "horizon_identity/readings.json"
OUT = HERE / "readings.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def apparatus(ldc, archive):
    require(__debug__, "Earlier chart checks require assertions")
    prior = json.loads(PRIOR.read_bytes())
    folder = ldc / "science/sphere_light"
    for path, checksum in prior["ldc_sha256"].items():
        require(digest(folder / path) == checksum, "Collider digest")
    sys.path.insert(0, str(folder))
    import light

    require(
        Path(light.__file__).resolve() == (folder / "light.py").resolve(),
        "Light source",
    )
    sample = json.loads(base.RAW.read_bytes())
    require(
        sample["manifests_sha256"] == prior["manifests_sha256"], "Release manifests"
    )
    for name, expected in prior["inputs_sha256"].items():
        require(digest(LAW / name) == expected, name)
    if archive:
        require(
            json.loads(json.dumps(base.marked.clock.m.aperture(archive))) == sample,
            "Mounted measurements differ",
        )
    survey = base.survey(sample)
    _, _, rings, rim, c, _, excluded = survey
    require(excluded == 14 and [list(e) for e in rim] == prior["links"], "Component")
    require(all(len(f) == 6 for f in rings), "Hexagons")
    cols = {s: rim.index(base.edge(*p)) for s, p in PORTS.items()}
    support = {s: [j for j, u in enumerate(c.row(i)) if u] for s, i in cols.items()}
    require(support == dict(R=[2], B=[1, 2], A=[0, 1], L=[0], E=[1]), "Port roles")
    for i, a, b in ((0, "A", "L"), (2, "B", "R")):
        edges = [base.edge(*p) for p in base.edges(rings[i])]
        require(
            abs(edges.index(rim[cols[a]]) - edges.index(rim[cols[b]])) == 3,
            "Opposite outside edge",
        )
    occupied = set(sum((PORTS[k] for k in "RBAL"), ()))
    require(len(occupied) == 8, "Overlapping ports")
    require([p for p in rim if occupied.isdisjoint(p)] == [PORTS["E"]], "Fifth edge")
    require(PORTS["B"][0] == base.CENTRE, "Observer 0")
    chart = SimpleNamespace(
        C=csr_matrix(np.asarray(c.tolist(), float)), area=lambda name: np.ones(3)
    )
    meta = {
        "release": prior["release"],
        "manifests_sha256": prior["manifests_sha256"],
        "ldc_sha256": prior["ldc_sha256"],
        "inputs_sha256": {
            str(p.relative_to(LAW)): digest(p)
            for p in (PRIOR, base.RAW, Path(hand.__file__), HERE / "DESIGN.md")
        },
        "ports": PORTS,
        "seed": SEED,
        "copies_per_query": hand.SHOTS,
        "banks": BANKS,
        "division_per_third": UNIT,
    }
    return survey, light.Stepper(chart), meta


class Arms:
    """Parallel calls, one active, one without reply and one parked."""

    def __init__(self, survey, step, prepared):
        _, seams, rings, self.rim, _, _, _ = survey
        self.step = step
        stock, initial = prepared
        self.matter = [stock.copy() for _ in range(3)]
        self.arm = [ElectricField(seams, initial, faces=rings) for _ in range(3)]
        self.E = np.array([[float(f.read(*p)) for f in self.arm] for p in self.rim])
        self.b = np.zeros((3, 3))

    def pulse(self, label, arms):
        u, v = PORTS[label]
        for j in arms:
            f, stock = self.arm[j], self.matter[j]
            t = swap_term(stock[u], stock[v], f.read(u, v))
            stock[u], stock[v] = t.left, t.right
            f.apply_term(u, v, t)
            inc = t.flux - t.prior_flux
            require(abs(inc) == 3, "Pulse charge")
            self.E[self.rim.index(base.edge(u, v)), j] += int(inc if u < v else -inc)
            div = f.divergence()
            require(
                all(div.get(x, 0) == CHARGE_THIRDS[w] for x, w in stock.items()),
                "Gauss",
            )

    def observe(self, label, j, k):
        u, v = PORTS[label]
        idx = self.rim.index(base.edge(u, v))
        signs = []
        for i in (j, k):
            r = self.arm[i].read(u, v)
            require(self.arm[i].read(v, u) == -r, "Facing reading")
            x = self.E[idx, i] * (1 if u < v else -1)
            require(abs(float(r) - x) < 1e-12, "Collider and exact responses")
            require(abs(round(x * UNIT) - round(r * UNIT)) <= 1, "Digitization")
            signs.append(int(round(x * UNIT)))
        return signs

    def advance(self):
        self.step.step(self.E, self.b)
        for f in self.arm:
            f.step()


def trial(survey, step, prep, src, dst, wait):
    arms = Arms(survey, step, prep)
    arms.pulse(src, (0, 1))
    call, reply = [], []
    launch = None
    for i in range(17):
        if launch is None:
            call.append(arms.observe(dst, 1, 2))
            if first(call) is not None:
                launch = i + wait
        if i == launch:
            arms.pulse(dst, (0,))
        reply.append(arms.observe(src, 0, 1))
        if first(reply) is not None:
            require(launch is not None and i > launch, "Early return")
            return {"call": call, "reply": reply}
        arms.advance()
    raise ValueError("No return")


def clocks(rng, short, long):
    def sample(a, b):
        return hand.hand_counts(a, b, 1.0, rng.uniform(-3, 3), hand.CHECKPOINTS, rng)[
            "moved_and_quarter_turned"
        ]

    t = first(long["call"])
    return {
        "prompt_home": sample(0, first(short["reply"])),
        "waited_home": sample(0, first(long["reply"])),
        "remote_wait": sample(t, t + WAIT),
    }


def measure(ldc=LDC, archive=None):
    survey, step, record = apparatus(ldc, archive)
    prep = [
        base.calibration(*survey[:6], homes=[p[side] for p in PORTS.values()])
        for side in (0, 1)
    ]
    record["positive_spectators"] = [
        sorted(u for u, v in st.items() if v == 1) for st, _ in prep
    ]
    rng = np.random.default_rng(SEED)
    pairs = {}
    for src, dst in permutations(PORTS, 2):
        rows = {}
        for side, role in enumerate(("forward", "reverse_charge")):
            for wait in (0, WAIT):
                rows[role + str(wait)] = trial(survey, step, prep[side], src, dst, wait)
        rows["hand"] = clocks(rng, rows["forward0"], rows["forward" + str(WAIT)])
        pairs[src + dst] = rows
    record["pairs"] = pairs
    record["analysis"] = analyze(record)
    return record


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--ldc", type=Path, default=LDC)
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    result = json.dumps(measure(args.ldc, args.archive), indent=2) + "\n"
    if args.create:
        with OUT.open("x") as f:
            f.write(result)
    require(OUT.read_text() == result, "Receipt drift")
    print(json.dumps(json.loads(result)["analysis"], indent=2))
