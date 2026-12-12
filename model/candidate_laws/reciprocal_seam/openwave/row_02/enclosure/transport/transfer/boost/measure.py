"""Compare a delayed electric moment response with the calibrated static gap."""

import argparse
from cmath import phase
from hashlib import sha256
import json
from pathlib import Path
import sympy as sp

from ......row_26.catalogue_source.transfer.support.static.beat import read as beat
from ......row_26.catalogue_source.transfer.support.static.pilot import read as pilot
from ..escape import measure as topology

OUT = Path(__file__).with_name("readings.json")
star = pilot.r
H = sp.Rational(1, 3)
KAPPA = 18


def anchor(data, geom):
    raw = (beat.HERE / "readings.json").read_bytes()
    clocks = json.loads(raw)
    assert clocks["parent_sha256"] == sha256(star.OUT.read_bytes()).hexdigest()
    row = star.verify(geom, star.MAIN, star.WORD)
    assert row in data["choices"]
    panel = beat.assay(geom, row)
    assert panel in clocks["contacts"]
    rates = panel["calibrations"][0]["banks"]
    gap = -3 * phase(beat.decode(rates[1], 6) / beat.decode(rates[0], 6))
    assert abs(gap - 1 / 6) < 1e-8 and row["work"] == "1/6"
    return dict(
        beat_sha256=sha256(raw).hexdigest(),
        low=row["low"],
        high=row["high"],
        gap=row["work"],
        decoded=round(gap, 9),
    )


def chart(collider=None):
    data, geom, P, B, A = pilot.fixture(collider)
    assert data["manifest_sha256"] == topology.native.MANIFEST
    sub, owners, d, _, _ = geom
    # Face 79 crosses the old aperture. Include every edge of all affected faces.
    pair = [
        json.loads(path.read_bytes())
        for path in (star.leak.halo.PARENT, star.leak.halo.HALO)
    ]
    links, _, c, areas, _ = topology.topology(
        {k: pair[0][k] + pair[1][k] for k in ("faces", "missing")}
    )
    faces = list(pilot.FACES)
    assert areas.extract(faces, faces) == A
    inject = sp.zeros(len(links), 6)
    for i, e in enumerate(sub):
        inject[links.index(e), :] = P[i, :]
    assert c[:, faces].T * inject == B
    assert all(sum(abs(v) for v in (c.T * inject)[:, j]) == 2 for j in range(6))
    low = d.T * sp.Matrix([-int(i in star.MAIN) for i in owners])
    assert not any(P.T * low)
    start = {
        i: 5
        if i in star.MAIN
        else 1
        if i in dict(star.WORD)
        else 4
        if i in star.UPPERS
        else 0
        for i in owners
    }
    word = [sub.index(tuple(sorted(e))) for e in star.WORD]
    total, high, _ = star.source.stroke(start, sub, word)
    assert total == P * sp.ones(6, 1)
    writes = []
    for label, stocks, sign in (("low", start, 1), ("high", high, -1)):
        for i, step in enumerate(word):
            w, after, _ = star.source.stroke(stocks, sub, [step])
            back, end, _ = star.source.stroke(after, sub, [step])
            assert w == sign * P[:, i] and back == -w and end == stocks
            assert d * w == sp.Matrix(
                [star.source.Q[after[x]] - star.source.Q[stocks[x]] for x in owners]
            )
            if i == 0:
                writes.append(dict(setting=label, change=sign, undo=-sign))
    origin = {
        k: data[k]
        for k in (
            "release",
            "run",
            "lead",
            "blocks",
            "manifest_sha256",
            "geometry",
            "halo",
        )
    }
    return origin, anchor(data, geom), writes, inject, c[:, faces], A


def pulses(mask, inject, c, area):
    """Test minus idle means. Low fires forward and high backward, then both undo."""
    kick = inject * mask
    record = {}
    for name, sign in (("low", 1), ("high", -1)):
        electric = sign * kick
        flux = sp.zeros(c.cols, 1)
        zero = sp.zeros(6, 1) if sign == 1 else sp.ones(6, 1)
        rows = []
        for n in (1, 2):
            flux -= H * c.T * electric
            electric += H * c * area.inv() * flux
            if n == 1:
                electric -= sign * kick
            rows.append(zero + inject.T * electric)
        record[name] = [zero, *rows]
    delays = []
    for n in (1, 2):
        r = {k: v[n] - v[0] for k, v in record.items()}
        assert r["high"] == -r["low"]
        delays.append(
            sp.cancel(mask.dot(r["high"] - r["low"]) / (2 * n * H**2 * KAPPA))
        )
    return record, delays


def matrix_proof(inject, c, area):
    B = c.T * inject
    X = c * area.inv() * B
    R = inject.T * X
    T = X.T * X
    assert R.rank() == 5 and not any(B * sp.ones(6, 1))
    # Restrict to last weight zero after subtracting the common constant.
    bounds = {}
    for label, M in (("lower", T - sp.Rational(18, 5) * R), ("upper", 8 * R - T)):
        minors = [M[:i, :i].det() for i in range(1, 6)]
        assert M == M.T and all(v > 0 for v in minors)
        bounds[label] = list(map(str, minors))
    return R, T, bounds


def run(collider=None):
    source, work, writes, inject, c, area = chart(collider)
    R, T, bounds = matrix_proof(inject, c, area)
    trials = {}
    for name, selected in (
        ("single", [0]),
        ("alternating", list(pilot.GROUPS[0])),
        ("uniform", list(range(6))),
    ):
        x = sp.Matrix([int(i in selected) for i in range(6)])
        records, ds = pulses(x, inject, c, area)
        assert KAPPA * ds[0] == x.dot(R * x)
        assert KAPPA * (ds[0] - ds[1]) == H**2 * x.dot(T * x) / 2
        assert (ds == [0, 0]) == (name == "uniform")
        if ds[0]:
            assert sp.Rational(5, 9) * ds[0] < ds[1] < sp.Rational(4, 5) * ds[0]
        trials[name] = dict(
            selected=selected,
            means={
                k: [list(map(str, v)) for v in values] for k, values in records.items()
            },
            responses=list(map(str, ds)),
            held_price=str(sp.Rational(work["gap"]) * ds[1] / ds[0]) if ds[0] else None,
        )
    return dict(
        source=source,
        clock=work,
        contacts=[list(e) for e in star.WORD],
        writes=writes,
        faces=list(pilot.FACES),
        areas=list(map(int, area.diagonal())),
        trials=trials,
        leading_minors=bounds,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", nargs="?", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
