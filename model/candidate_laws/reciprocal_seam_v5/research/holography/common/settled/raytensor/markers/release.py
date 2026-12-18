"""Fresh preparation and detector records on replicas of v5 World fork 204."""

import argparse
from functools import cache
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from . import apparatus as a

SEED = 202612171816
N = 2**40
OUTPUT = a.HERE / "measurements.json"
READERS = ("blank", "sum", "difference", "first", "split", "pilot", "other",
           "turned", "second_turn")
FREE = ((6, 1), (5, 0), (3,), (4, 2))
BANKS = ((0, 2), (4, 6))


def programs():
    plans = {name: a.launch(name) for name in a.FORMS}
    shift = tuple((k, 1) for group in BANKS for k in group)
    plans.update(turned=plans["pilot"]+shift, second_turn=plans["other"]+shift, sharp=())
    return plans


def stops():
    for name in programs():
        yield name, dict(start=name, layers=(), count=0, extra=False, full=True)
    for name in ("pilot", "other", "reverse", "split", "sharp"):
        for endpoint, layers, count in (("report", BANKS, 1), ("one", FREE, 1),
                                        ("late", FREE, 1025)):
            yield f"{name}_{endpoint}", dict(start=name, layers=layers, count=count,
                                              extra=False, full=name in ("pilot", "other"))
    for name in ("blank", "sum", "difference"):
        yield name+"_hold", dict(start=name, layers=FREE, count=64, extra=False, full=True)
    for m in range(4):
        yield f"pilot_cu_{m}", dict(start="pilot", layers=FREE, count=m, extra=True, full=False)


def collider(root, job=None):
    if job is None:
        job = dict(edges=a.EDGES, plans=programs(), readers=READERS, stops=dict(stops()),
                   check=["pilot_one", "other_report", "sharp", "sum_hold"])
    proc = subprocess.run(["node", str(a.HERE / "collider.mjs"), str(root)],
                          input=json.dumps(job), capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-1600:])
    return json.loads(proc.stdout)


@cache
def sector(field):
    return a.source.p.law.Sector(
        [(a.HOMES[i], a.HOMES[j]) for i, j in a.EDGES],
        dict(zip(a.HOMES, a.START, strict=True)), [field]*len(a.EDGES))


@cache
def opening(field):
    reg = sector(field)
    assert len(reg.words) == 306
    seats = [a.HOMES.index(h) for h in reg.owners]
    coord = [(seats[row.index(5)], seats[row.index(2)]) for row in reg.words]
    ids = np.array([coord.index(pair) for pair in a.LOCATIONS])
    masks = [(np.array(reg.words)[:, reg.owners.index(h)] == 1) for h in a.HOMES]
    return ids, masks


@cache
def gate(field, edge):
    # OPH generator in native owner order. Each contact has only one exchange partner.
    h = sector(field)._generator((edge,))
    return csr_matrix(expm(-1j*h))


@cache
def matching(field, group):
    ids, _ = opening(field)
    h = sector(field)._generator(group)
    outside = np.setdiff1d(np.arange(len(h)), ids)
    assert not h[np.ix_(ids, outside)].any()
    return h[np.ix_(ids, ids)]


@cache
def unitary(field, layers):
    u = np.eye(56)
    for group in layers:
        u = expm(-1j*matching(field, group)) @ u
    return u


def prepare(field, steps):
    ids, masks = opening(field)
    v = sector(field).launch()
    costs = []
    for j, power in steps:
        if power:
            for _ in range(power):
                v = gate(field, j) @ v
        else:
            v = v*masks[j]
            costs.append(float(np.vdot(v, v).real))
    np.testing.assert_allclose(np.vdot(v[ids], v[ids]), np.vdot(v, v), atol=1e-13, rtol=0)
    return v[ids], costs


def predictions(field):
    cols, costs, rows = {}, {}, {}
    for key, plan in programs().items():
        cols[key], costs[key] = prepare(field, plan)
    for key, stop in stops():
        u = unitary(field, stop["layers"])
        v = np.linalg.matrix_power(u, stop["count"]) @ cols[stop["start"]]
        if stop["extra"]:
            v = unitary(field, ((5,),)) @ v
        questions = READERS if stop["full"] else READERS[:3]
        hits = [abs(np.vdot(cols[k], v))**2 for k in questions] if field == -2 else []
        rows[key] = dict(probs=abs(v)**2, hits=hits)
    return dict(costs=costs, rows=rows)


def compare(left, right):
    def arrays(x):
        for v in x["costs"].values():
            yield from v
        for item in x["rows"].values():
            yield from item["probs"]
            yield from item["hits"]

    np.testing.assert_allclose(list(arrays(left)), list(arrays(right)), atol=1e-11, rtol=0)


def canonical(p):
    """Round cumulative rates before differencing so that the last bin also has bounded error."""
    return np.rint(np.asarray(p)*2**34)/2**34


def draw(rng, data):
    # Every failure stage contributes a bin. Sample branches of the same
    # law on independent copies for each terminal question.
    histories, shots = {}, {}
    for key, levels in data["costs"].items():
        losses = -np.diff(canonical([1, *levels, 0]))
        if min(losses) < 0:
            raise ValueError("A helper question gained probability")
        histories[key] = rng.multinomial(N, losses).tolist()
    for key, stop in stops():
        result = data["rows"][key]
        probs = np.asarray(result["probs"])
        cumulative = canonical(np.cumsum(probs))
        p = cumulative[-1]
        failed = 1-p
        hits = []
        for h in result["hits"]:
            hit = canonical(h)
            missed, yes, _ = rng.multinomial(N, [failed, hit, p-hit])
            hits.append([int(missed), int(yes)])
        seats = rng.multinomial(N, np.diff([0, *cumulative, 1])).tolist()
        shots[key] = dict(positions=seats, returns=hits)
    return dict(helpers=histories, shots=shots)


def experiment(root=None):
    reg = a.registration()
    other = collider(root) if root is not None else None
    rng = np.random.default_rng(SEED)
    result = dict(registration=reg, seed=SEED, trials=N)
    for name, field in (("balanced", -2), ("detuned", -1)):
        theory = predictions(field)
        if other is not None:
            compare(theory, other[name])
            theory = other[name]
        result[name] = draw(rng, theory)
    return result


def render(doc):
    head = json.dumps({k: doc[k] for k in ("registration", "seed", "trials")}, indent=2)
    blocks = []
    for name in ("balanced", "detuned"):
        groups = []
        for key in ("helpers", "shots"):
            rows = [f'      "{k}": '+json.dumps(v) for k, v in doc[name][key].items()]
            groups.append(f'    "{key}": {{\n'+",\n".join(rows)+"\n    }")
        blocks.append(f'  "{name}": {{\n'+",\n".join(groups)+"\n  }")
    return head[:-2]+",\n"+",\n".join(blocks)+"\n}\n"


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("collider", type=Path)
    cmd.add_argument("--write", action="store_true")
    args = cmd.parse_args()
    record = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(render(record), encoding="utf-8", newline="\n")
    elif render(record) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Detector records differ")
    for mode in ("balanced", "detuned"):
        print(mode, {k: v[-1]/N for k, v in record[mode]["helpers"].items()})
