"""Price the two-lower footprint by moving both markers. Withhold A to B."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess

import sympy as sp

from . import measure as m
from .....light_balance.support.medium import measure as src

OUT = Path(__file__).with_name("lead.json")
BASE = 1553752000
# Group IDs 0 and 2 use the lead before and after its booked transfer.
GROUPS = {0: (664, 999), 2: (667, 999), 1: (644, 998), 5: (666, 1016), 6: (691, 996)}
TRIPS = {
    (1, 5): ((644, 968, 1016), (998, 665, 667, 666)),
    (1, 6): ((644, 688, 691), (998, 999, 996)),
    (5, 6): ((666, 689, 691), (1016, 996)),
    (0, 1): ((664, 688, 644), (999, 998)),
    (0, 5): ((664, 667, 666), (999, 996, 1016)),
    (0, 6): ((664, 688, 691), (999, 996)),
    (2, 1): ((667, 664, 688, 644), (999, 998)),
    (2, 5): ((667, 666), (999, 996, 1016)),
    (2, 6): ((667, 664, 688, 691), (999, 996)),
}


def endpoint(path):
    links = list(zip(path, path[1:]))
    return links + links[-2::-1]


def swap(positions, moves):
    stocks = positions.copy()
    for i, j in moves:
        stocks[i], stocks[j] = stocks[j], stocks[i]
    return stocks


class Lead(m.Instrument):
    def __init__(self, data):
        self.faces = data["charts"][0]["faces"]
        self.links, c = src.incidence(self.faces)
        self.sites = sorted({x for e in self.links for x in e})
        self.configure(c, sp.eye(c.cols))
        self.checks = []

    def trial(self, station, moves, extra=F(0)):
        stocks = station.copy()
        q = sp.Matrix([m.t.Q[station[k - BASE]] for k in self.sites])
        assert sum(q) == 0
        g = tuple(map(F, self.lift * q[:-1, :]))
        w = [0] * len(g)
        for i, j in moves:
            term = m.t.swap_term(stocks[i], stocks[j])
            stocks[i], stocks[j] = term.left, term.right
            k = self.links.index((BASE + min(i, j), BASE + max(i, j)))
            w[k] += (1 if i < j else -1) * term.flux
        assert stocks == swap(station, moves)
        self.checks.append(
            dict(
                stocks={BASE + k: v for k, v in station.items()},
                initial=list(map(str, g)),
                moves=[[i + BASE, j + BASE] for i, j in moves],
                finalStocks={BASE + k: v for k, v in stocks.items()},
                w=w,
            )
        )
        return self.arm(g, tuple(w), delta=extra), w

    def exchange_pair(self, station, moves, extra=F(0)):
        f, u = self.trial(station, moves, extra)
        r, v = self.trial(swap(station, moves), moves[::-1], -extra)
        assert u == [-x for x in v]
        return [f, r], sum(x * x for x in u)


def run(collider=None):
    data = json.loads(src.reference.OUT.read_text())
    native = json.loads(src.OUT.read_text())["native"]
    if collider:
        assert src.acquire(collider, data) == native
    lead = Lead(data)
    station = {int(x) - BASE: v for x, v in native["initial"].items()}
    assert (station[664], station[688], station[667]) == (6, 0, 0)
    # Select the observed sharp zero-transfer result of the strict contact.
    station.update({664: 5, 688: 4})
    assert all(
        [int(lab != 0), m.t.Q[lab]] == data["source"]["load_and_thirds"][str(BASE + i)]
        for i, lab in station.items()
    )
    received = swap(station, [(664, 667)])
    fixture = {k: 1 for k in station}
    fixture.update({664: 5, 999: 5, 996: 0, 1016: 0, 968: 0, 644: 4, 688: 4})
    assert sorted(fixture.values()) == sorted(station.values())
    loop = [664, 996, 1016, 968, 644, 688, 664]
    moves = list(zip(loop, loop[1:])) + [(644, 688), (968, 644)]
    assert swap(fixture, moves) == fixture
    rates, size = lead.exchange_pair(fixture, moves)
    assert size == 54
    bank = dict(loop=rates, pairs={})
    for (i, j), paths in TRIPS.items():
        lower = GROUPS[i]
        active = (received if i == 2 else station).copy()
        if i in m.SUPPLIERS:
            active.update({k: 1 for k in GROUPS[0]})
            active.update({k: 5 for k in lower})
        moves = endpoint(paths[0]) + endpoint(paths[1])
        assert sorted(k for k, v in swap(active, moves).items() if v == 5) == sorted(
            GROUPS[j]
        )
        rates, size = lead.exchange_pair(active, moves)
        assert size == 16 * sum(len(p) - 1 for p in paths)
        bank["pairs"][m.name(i, j)] = dict(paths=paths, write_squared=size, xy=rates)
    gain, start, finish = m.decode(bank)
    prediction = finish - start
    # Calibrate twice without using the held transfer. Repeat 0 to 1 on
    # the far side of the face, which increases the squared write by 32.
    alternate, size = lead.exchange_pair(
        station, endpoint([664, 996, 1016, 968, 644]) + endpoint([999, 998])
    )
    short = bank["pairs"]["01"]
    assert size - short["write_squared"] == 32
    gain_check = (m.half_angle(alternate) - m.half_angle(short["xy"])) / 32
    assert abs(gain - gain_check) < 1e-10

    held, size = lead.exchange_pair(station, [(664, 667)])
    assert size == 9
    observed = m.held_difference(held)
    radiation = 3 * m.half_angle(held)
    assert abs(observed - prediction) < 1e-10
    assert abs(radiation - 1 / 14) < 1e-10
    assert abs(start - 355 / 1008) < 1e-10 and abs(finish - 391 / 1008) < 1e-10

    def sensitivity(owners):
        difference = sum((received[i] == 5) - (station[i] == 5) for i in owners)
        return lead.exchange_pair(station, [(664, 667)], F(difference, 12))[0]

    local = sensitivity([667])
    common = sensitivity(station)
    assert (
        common == held and abs(m.held_difference(local) - prediction - 1 / 12) < 1e-10
    )
    if collider:
        payload = dict(links=lead.links, faces=lead.faces, tests=lead.checks)
        subprocess.run(
            ["node", OUT.with_suffix(".mjs"), collider],
            check=True,
            input=json.dumps(payload).encode(),
        )
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        lead=data["lead"],
        address_base=BASE,
        group_pairs=GROUPS,
        source=src.A,
        receiver=src.B,
        neutral=src.H,
        other_lower=src.FIXED,
        bank=bank,
        gain=round(gain, 12),
        alternate_01=alternate,
        alternate_gain=round(gain_check, 12),
        estimated=[round(start, 11), round(finish, 11)],
        predicted_gap=round(prediction, 11),
        held=held,
        measured_gap=round(observed, 11),
        circulation=round(radiation, 11),
        receiver_only=local,
        receiver_only_gap=round(m.held_difference(local), 11),
        common=common,
        single_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    text = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(text)
    m.check_readings(json.loads(text), json.loads(OUT.read_bytes()))
    print(
        "Verified the catalogue lead, both placements and held transfer into the vacancy."
    )
