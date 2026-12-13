"""Six separate v4 releases on the static comparison's recorded contact pairs."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import dynamics as d


OUT = Path(__file__).with_suffix(".json")
SUPPORT = (
    OUT.parents[3] / "reciprocal_seam/openwave/row_26/catalogue_source/transfer/support"
)
BASE = 1553752000
UNIT = 10**12
CHI = 1 / d.PHASE_DENOMINATOR


def placement():
    """Reconstruct both sharp gradients from face boundaries, without v3 dynamics."""
    raw = (SUPPORT / "static/readings.json").read_bytes()
    record = json.loads(raw)
    faces, absent = [], set()
    for path, key, size in (
        ("rings.json", "geometry", 284),
        ("leak/halo.json", "halo", 449),
    ):
        packed = (SUPPORT / path).read_bytes()
        assert sha256(packed).hexdigest() == record[key]
        data = json.loads(packed)
        absent.update(map(tuple, data["missing"]))
        for group in data["faces"]:
            faces.append(
                [
                    (a, b)
                    for ring in group
                    for a, b in zip(ring, ring[1:] + ring[:1], strict=True)
                ]
            )
        edges = {tuple(sorted(e)) for face in faces for e in face} - absent
        assert len(edges) == size
    assert len(faces) == 100
    sites = set().union(*edges)
    centres = set(record["main"])
    donors = {y for e in edges for x, y in (e, e[::-1]) if x in centres}
    core = centres | donors
    crossing = {
        (x, y) for e in edges for x, y in (e, e[::-1]) if x in core and y not in core
    }
    [entry] = [c for c in record["choices"] if c["centres"] == record["main"]]
    assert sorted(donors) == entry["donors"] and len(donors) == 6
    assert crossing == set(map(tuple, entry["swaps"]))
    assert {x for x, _ in crossing} == donors and len({y for _, y in crossing}) == 6
    prices = []
    for high in (False, True):

        def potential(a):
            return -int(a in centres) - int(high and a in core)

        colours = {y if high else x for x, y in crossing}
        assert len(centres | set(record["upper"]) | colours) == 10
        div = dict.fromkeys(sites, 0)
        square = 0
        for a, b in edges:
            flux = potential(a) - potential(b)
            square += flux**2
            div[a] += flux
            div[b] -= flux
        for face in faces:
            assert (
                sum(
                    potential(a) - potential(b)
                    for a, b in face
                    if tuple(sorted((a, b))) not in absent
                )
                == 0
            )
        for a in sites:
            label = (
                5
                if a in centres
                else 1
                if a in colours
                else 4
                if a in record["upper"]
                else 0
            )
            assert div[a] == d.CHARGE_THIRDS[label]
        for a, b in crossing:
            assert potential(a) - potential(b) == -int(high)
        prices.append(Fraction(square, 36))
    assert list(map(str, [*prices, prices[1] - prices[0]])) == [
        entry[x] for x in ("low", "high", "work")
    ]
    keys = (
        "run",
        "release",
        "blocks",
        "lead",
        "manifest_sha256",
        "index_sha256",
        "geometry",
        "halo",
    )
    return dict(
        acquisition={k: record[k] for k in keys},
        static_sha256=sha256(raw).hexdigest(),
        centres=[BASE + x for x in record["main"]],
        uppers=[BASE + x for x in record["upper"]],
        contacts=[[BASE + x, BASE + y] for x, y in entry["swaps"]],
        parent_prices=list(map(str, prices)),
    )


def observe(edge, label=1, field=0):
    """Raw terminal rates on fresh copies, each arm with its own sharp launch."""
    a, b = edge
    records = []
    for high in (False, True):
        arm = d.Sector(
            [edge],
            {a: 0 if high else label, b: label if high else 0},
            [field - int(high) * d.CHARGE_THIRDS[label]],
        )
        assert dict(zip(arm.owners, arm.exterior, strict=True)) == {
            a: d.CHARGE_THIRDS[label] - field,
            b: field,
        }
        assert arm.layers == ((0,),)
        terminal = []
        for n in range(3):
            v = arm.evolve(n)
            p = abs(v) ** 2
            received = sum(
                prob
                for word, prob in zip(arm.words, p, strict=True)
                if word[arm.owners.index(b)] == label
            )
            square = sum(
                f[0] ** 2 * prob for f, prob in zip(arm.fluxes, p, strict=True)
            )
            odd = np.linalg.norm(v - v[arm.swaps[0]]) ** 2 / 4
            work = arm.work(v, (0,))
            assert (
                abs(
                    work["total"] - d.WORK_PER_PHASE * (CHI * square + 2 * d.RATE * odd)
                )
                < 1e-13
            )
            terminal.append([round(x * UNIT) for x in (received, square, odd)])
        records.append(terminal)
    return dict(low=records[0], high=records[1])


def run():
    result = placement()
    banks = [observe(edge) for edge in result["contacts"]]
    assert all(bank == banks[0] for bank in banks)
    edge = result["contacts"][0]
    return dict(
        **result,
        unit=UNIT,
        columns=["stock_at_receiver", "electric_square", "odd"],
        counts=[0, 1, 2],
        each=banks[0],
        first_neutral=observe(edge, label=4),
        first_shifted=observe(edge, field=1),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if parser.parse_args().write:
        OUT.write_text(json.dumps(run(), indent=2) + "\n")
    else:
        assert run() == json.loads(OUT.read_bytes())
        print("Verified both launches on six contacts and both first-contact controls.")
