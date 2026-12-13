"""Resolve two stationary placement gaps from a common herald and two counted opportunities."""

import argparse
from hashlib import sha256
import json
from math import acos, atan2, exp, sqrt
from pathlib import Path
import subprocess

from mpmath import mp
import sympy as sp

from .. import measure as reference
from ..phase import incidence
from ..measure import A, H, B, l

HERE = Path(__file__).parent
OUT = HERE / "readings.json"
T, X, FIXED = 1553752968, 1553752644, 1553752999
PATHS = [[[H, A]], [[H, X], [X, T], [H, X]]]
OMEGA = [sqrt(k - k * k / 36) for k in (4, 7)]
ANGLES = [acos(1 - k / 18) for k in (4, 7)]
WAITS = (0, 1, 99, 113)


def acquire(collider, data):
    assert reference.archive(collider) == data["source"]
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    chart = data["charts"][0]
    labels, contacts = {}, []
    for start, face in enumerate(chart["faces"]):
        i, s = l.A, start
        for x, y in reference.walk(face):
            key, peers, ports, back, row, e = get(i)
            j, t = peers[s], back[s]
            far, _, p, _, other, f = get(j)
            assert (key, far) == (x, y)
            # Representative colour 1. Only the sharp charges enter the bookings.
            labels[x] = {(2, -3): 6, (0, 0): 0, (1, 0): 4, (1, -3): 5, (1, 1): 1}[
                row[0], e[5]
            ]
            if (x, y) in [(A, H), (A, B), (X, H), (T, X)]:

                def rank(r, b):
                    return r[8 + 2 * b] + 256 * r[9 + 2 * b]

                assert rank(row, s) == rank(other, t)
                assert e[s] == -f[t]
                contacts.append(
                    dict(
                        source=[x, s, ports[s]],
                        peer=[y, t, p[t]],
                        rank=rank(row, s),
                        guard=row[4 + s] >> 4,
                        transfer=e[s],
                    )
                )
            i, s = j, (t + 1) % 3
    order = {r["peer"][0]: r for r in contacts if r["source"][0] == A}
    assert [
        (order[v]["rank"], order[v]["guard"], order[v]["transfer"]) for v in (H, B)
    ] == [(4, 1, 0), (5, 0, 0)]
    assert len(contacts) == 4 and [labels[x] for x in (A, H, B, T, X, FIXED)] == [
        6,
        0,
        0,
        4,
        1,
        5,
    ]
    payload = dict(
        A=A,
        H=H,
        B=B,
        labels=labels,
        paths=PATHS,
        faces=chart["faces"],
        links=chart["links"],
    )
    replay = json.loads(
        subprocess.check_output(
            ["node", HERE / "acquire.mjs", collider],
            input=json.dumps(payload),
            text=True,
        )
    )
    return dict(
        contacts=contacts, initial={str(x): labels[x] for x in sorted(labels)}, **replay
    )


def work(e):
    return e.dot(e) / 36


def standing(chart, homes, permit_vacancy=False):
    links, m = incidence(chart["faces"])
    assert links == [(x, y) for x, y, _ in chart["links"]]
    sites = sorted(set(sum(chart["faces"], [])))
    d = sp.Matrix([[int(x == a) - int(x == b) for a, b in links] for x in sites])
    lift = d.T * (d * d.T + sp.ones(len(sites))).inv()
    fields = {}
    for site in sites:
        load, q = homes.get(str(site), [0, 0])
        if site == FIXED or q == 1 or (not load and not permit_vacancy):
            continue
        charges = sp.Matrix(
            [
                -3 if x in (FIXED, site) else int(homes.get(str(x), (0, 0))[1] == 1)
                for x in sites
            ]
        )
        e = lift * charges
        assert d * e == charges and not any(m.T * e)
        fields[site] = e
    assert fields[A] == sp.Matrix([sp.Rational(v) for _, _, v in chart["links"]])
    return fields, m


def modes(m, residual):
    # Remove the static gradient first. The residual must be a pure loop field.
    assert m.T * m == 7 * sp.eye(3) - sp.ones(3)
    p = m.T * residual
    low = sum(p) ** 2 / 12
    high = (p.dot(p) - sum(p) ** 2 / 3) / 7
    assert low + high == residual.dot(residual)
    return low, high


def means(powers):
    return [float(x) / (36 * w) for x, w in zip(powers, OMEGA, strict=True)]


def compare(start, end, residual, m, initial):
    # Keep exact field costs through the long wait and round only the rates.
    ctx = mp.clone()
    ctx.dps = 45
    angles = [ctx.acos(1 - ctx.mpf(k) / 18) for k in (4, 7)]

    def number(x):
        return ctx.mpf(int(x.p)) / int(x.q)

    def occupations(values):
        return [number(x) / (108 * ctx.sin(t)) for x, t in zip(values, angles, strict=True)]

    def rate(x):
        return int(ctx.nint(x * 10**14)) / 10**14

    powers = modes(m, residual)
    occupation = occupations(powers)
    p0 = ctx.exp(-sum(occupation))
    # A lower tag alone leaves displacement v from the split. In each eigenspace
    # u and v have a common oscillator phase because both are pure electric writes.
    incoming = occupations(modes(m, initial))
    combined = occupations(modes(m, initial + residual))
    cross = [
        (c - a - b) / 2 for c, a, b in zip(combined, incoming, occupation, strict=True)
    ]

    gap = work(end) - work(start)
    ratio = ctx.exp(-1j * number(gap) / 3)
    rows = []
    for n in WAITS:
        # Joint arrival and vacuum. Multiply both branch amplitudes by sqrt(p0).
        # The late alternative has factor 1 or -i. Keep both timing outcomes.
        z = ratio**n
        joint = [p0 * abs(z + v) ** 2 / 4 for v in (1, -1j)]
        raw = z * ctx.exp(
            sum(
                b * (ctx.exp(-1j * n * t) - 1)
                for b, t in zip(occupation, angles, strict=True)
            )
        )
        # <0|R D(u)D(v)|0> and <0|D(u)R D(v)|0>, with the common phase removed.
        early = z * ctx.exp(-sum(combined) / 2)
        late = ctx.exp(
            -sum(incoming + occupation) / 2
            - sum(
                x * ctx.exp(-1j * t * n) for x, t in zip(cross, angles, strict=True)
            )
        )
        record = dict(
            vacuum=joint,
            marked=p0 / 2,
            unfiltered=[(1 + raw.real) / 2, (1 - raw.imag) / 2],
            tag_only=[abs(early + v * late) ** 2 / 4 for v in (1, -1j)],
        )
        rates = {
            k: [rate(x) for x in v] if isinstance(v, list) else rate(v)
            for k, v in record.items()
        }
        rows.append(dict(wait=n, **rates))
    x, y = rows[1]["vacuum"]
    r = rows[1]["marked"]
    estimate = 3 * atan2(y - r, x - r)
    assert abs(estimate - float(gap)) < 1e-12
    return dict(
        gap=str(gap),
        squared_projections=list(map(str, powers)),
        radiation=str(work(residual)),
        vacuum_probability=rate(p0),
        rates=rows,
        one_record_inference=round(estimate, 12),
    )


def run(collider=None):
    raw = reference.OUT.read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == l.MANIFEST
    base = data["charts"][0]
    homes = {
        x: v
        for x, v in data["source"]["load_and_thirds"].items()
        if int(x) in sum(base["faces"], [])
    }
    native = (
        acquire(collider, data) if collider else json.loads(OUT.read_text())["native"]
    )
    fields, m = standing(base, homes)
    assert sorted(fields, key=lambda i: work(fields[i])) == [H, A, T]
    opening = {A: 0.0, H: 0.0}
    incoming = []
    for hit in native["opening"]:
        t = hit["term"]
        target = A if t["left"] == 5 else H
        residual = sp.Matrix(list(map(sp.Rational, hit["field"]))) - fields[target]
        if target == H:
            incoming.append(residual)
        probability = exp(-sum(means(modes(m, residual))))
        opening[target] += (t["amplitudeHalves"] / 2) ** 2 * probability
    assert len(incoming) == 2 and incoming[0] == incoming[1]
    lines = {}
    for site, trial in zip((A, T), native["deliveries"], strict=True):
        w = sp.Matrix(list(map(sp.Rational, trial["kick"])))
        lines[str(site)] = compare(
            fields[H], fields[site], fields[H] + w - fields[site], m, incoming[0]
        )

    def costs(values):
        return {
            str(i): str(work(values[i]))
            for i in sorted(values, key=lambda x: work(values[x]))
        }

    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        lead=data["lead"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Three occupied weak sites. Supplied static opening and ideal radiation projection.",
        native=native,
        paths=PATHS,
        fixed_lower=FIXED,
        stationary=costs(fields),
        joint_opening=dict(
            lower_at_A_vacuum=round(opening[A], 14),
            lower_at_H_vacuum=round(opening[H], 14),
            radiation=round(1 - sum(opening.values()), 14),
        ),
        rates="Per H + vacuum herald except tag_only, per H herald. Settings 1 and -i. Arrival with final vacuum except unfiltered.",
        lines=lines,
        with_vacancies=costs(standing(base, homes, True)[0]),
        added_face=data["charts"][1]["faces"][-1],
        wider=costs(standing(data["charts"][1], homes)[0]),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert body == OUT.read_text()
    else:
        OUT.write_text(body)
