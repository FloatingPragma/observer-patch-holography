"""Mean-balanced strict service and work spread from two partner reversals."""

import argparse
import cmath
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import repair_terms
from . import measure as f

OUT = Path(__file__).with_name("work.json")
A, H, B = f.b.A, f.b.H, f.b.B
OFFSET = 1553752000
ORDER = [(OFFSET + 996, 1), (H, 4), (B, 5)]


def service(collider):
    model = f.b.support.l
    get = model.native(model.ARCHIVE, collider.resolve() / "docs/LSS")
    centre, neighbours, _, reverse, row, _ = get(model.A)
    assert centre == A
    order = []
    for s, i in enumerate(neighbours):
        v, _, _, _, peer, _ = get(i)
        t = reverse[s]
        rank = int(row[8 + 2 * s]) + 256 * int(row[9 + 2 * s])
        assert rank == int(peer[8 + 2 * t]) + 256 * int(peer[9 + 2 * t])
        order.append((int(v), rank))
    assert sorted(order, key=lambda p: p[1]) == ORDER


def read(rates):
    first, second = [complex(2 * x - 1, 2 * y - 1) for x, y in rates]
    return (-cmath.phase(first) / f.DT, -log(abs(second)) / (2 * f.DT**2))


def opening(chart):
    links, m = f.phase.incidence(chart["faces"])
    sites = sorted(set(sum(chart["faces"], [])))
    # The 13-site preparation with four additional vacant seats before the moves.
    label = dict.fromkeys(sites, 0)
    for j, colour in zip([644, 666, 691, 996, 998, 1016], [1, 2, 3] * 2, strict=True):
        label[j + OFFSET] = colour
    label[A], label[f.OTHER], label[f.b.STORE] = 6, 5, 4
    for x, y in [(996, 999), (997, 1016)]:
        a, b = OFFSET + x, OFFSET + y
        label[a], label[b] = label[b], label[a]

    # Same stock counts. No displacement retained from preparing the new gradient.
    def strict(x, y):
        return len(repair_terms(label[x], label[y])) > 1

    assert next(v for v, _ in ORDER if strict(A, v)) == H
    assert [x for x in sites if label[x] == 6] == [A]
    d = sp.Matrix([[int(z == x) - int(z == y) for x, y in links] for z in sites])
    q = sp.Matrix([f.b.native.Q[label[z]] for z in sites])
    e = d.T * (d * d.T + sp.ones(len(sites))).inv() * q
    assert d * e == q and not any(m.T * e)
    i = links.index((A, H))
    w = sp.zeros(len(links), 1)
    w[i] = 3
    v = e[i]
    assert v == -sp.Rational(3, 2) and (e + w).dot(e + w) == e.dot(e)
    r = m * (m.T * m).inv() * m.T * w
    assert d * r == sp.zeros(len(sites), 1)
    return (
        m,
        e,
        w,
        dict(
            labels=label,
            prior=str(v),
            after=str(v + 3),
            radiation=str(r.dot(r) / 36),
            stationary=str(-r.dot(r) / 36),
        ),
    )


def run(collider=None):
    src = f.b.support.OUT.read_bytes()
    data = json.loads(src)
    if collider is not None:
        assert f.b.support.archive(collider) == data["source"]
        service(collider)
    info = {k: data[k] for k in ("release", "run", "lead", "manifest_sha256")}
    m, e, w, balance = opening(data["charts"][3])
    terms = f.b.run(collider)["arms"][0]["signed_terms"]
    balanced = f.simulate(m, e, w, terms)
    assert f.decode(balanced)["stationary"] is None
    rates = {
        k: v["rates"]
        for k, v in json.loads(f.OUT.read_text())["cases"].items()
        if k in ("H", "B", "other_lower_moved", "added_loop")
    }
    rates["balanced"] = balanced
    rows = {}
    for name, detail in rates.items():
        mean, variance = read(detail[:2])
        rows[name] = dict(
            rates=detail[:2],
            mean=round(mean, 10),
            variance=round(variance, 10),
            deviation=round(sqrt(variance), 10),
        )
    return dict(
        **info,
        receipts_sha256=sha256(src).hexdigest(),
        order=ORDER,
        scope="Simulated conditional field work after a transfer, c5 opening.",
        balanced=balance,
        cases=rows,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == text
    else:
        OUT.write_text(text)
