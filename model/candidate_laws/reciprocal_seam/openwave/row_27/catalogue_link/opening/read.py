"""Two fixed catalogue panels after a single strict primary operation."""

import argparse
import cmath
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import cos, sin
from pathlib import Path
import subprocess

import numpy as np

from .....electric import repair_terms, swap_term
from ....row_26.catalogue_source.opening import price
from ..broadcast import read as r

HERE = Path(__file__).resolve().parent
CENTRES = {38077: (1360103492, 1360103541), 77348: (1360241577, 1360241362)}


def star(p, C, f, root):
    """Neutral instrument with a static gradient confined to its three edges."""
    rim = r.winding(p, C, f)
    t = rim.index(root)
    ring = rim[t:] + rim[:t]
    side = [z[:6] for z in p["taps"] if root in (z[0], z[3])]
    leaves = [z[0] + z[3] - root for z in side]
    assert len(set(leaves)) == len(side) == 3
    assert set(leaves) & set(ring) == {ring[1], ring[5]}
    gradient = np.array([(z[3] == root) - (z[0] == root) for z in p["taps"]], int)
    assert gradient @ gradient == 3 and not (C.T @ gradient).any()
    path = (
        [(1, 2)]
        + [(j, (j + 1) % 6) for j in range(6)]
        + [(j, j + 1) for j in range(4, 0, -1)]
        + [(1, 2)]
    )
    lookup = {(z[0], z[3]): (i, 1) for i, z in enumerate(p["taps"])}
    lookup.update({(b, a): (i, -1) for (a, b), (i, _) in list(lookup.items())})
    for sign in (1, -1):
        word = [5, 1, 0, 0, 0, 2]
        write = np.zeros(len(C), int)
        for a, b in path[::sign]:
            idx, d = lookup[ring[a], ring[b]]
            u = swap_term(word[a], word[b])
            word[a], word[b] = u.left, u.right
            write[idx] += d * u.flux
        assert word == [5, 1, 0, 0, 0, 2]
        np.testing.assert_array_equal(write, 3 * sign * C[:, f])
    return dict(
        centre=root, neighbours=leaves, rim=ring, slots=side, exchanges=len(path)
    ), gradient


def incoming(p, C, source, f, g):
    """First three turns. Every face excited on the first has all neighbours."""
    initial = np.flatnonzero(C.T @ source)
    assert all(
        min(p["left"][i], p["right"][i]) >= 0
        for j in initial
        for i in np.flatnonzero(C[:, j])
    )
    field = np.array(source, dtype=object)
    weights = np.array([Q(2, k) for k in p["corners"]])
    turn = np.zeros(len(weights), dtype=object)
    values = []
    for n in (1, 2, 3):
        turn = turn - weights * (C.T @ field)
        field = field + (C @ turn) / 3
        values.append([turn[f], turn[g]])
        if n == 1:
            # Cross cost of inserting either signed pilot is zero, shear included.
            assert list(field) == r.send.step(p, source)
            assert C[:, f] @ field == C[:, f] @ (C @ turn) == 0
    assert values[:2] == [[0, 0], [0, 0]] and all(values[2])
    return values


def hands(owners, seed):
    rng = np.random.default_rng(seed)
    labels = []
    for i, owner in enumerate(owners):
        h = r.commission_hand(owner, 4, 1 + i % 2, 0.2 + 0.13 * i, rng)
        times = [int(r.read_hand(h, t)["reference_intervals"]) for t in range(5)]
        assert times == list(range(5))
        labels.append(dict(**h, labels=times))
    return labels


def passive(s, mark):
    angle = float(s) / 6
    phi = float(mark) / 6

    def sample(sign):
        return sum(cmath.exp(1j * (sign * phi + t)) / 2 for t in (0, angle))

    direct, rev = sample(1), sample(-1)
    offset = cmath.phase(direct) - phi
    pilot = cmath.phase(direct / rev) / 2
    assert abs(offset - angle / 2) < 2e-16 and abs(pilot - phi) < 2e-16
    assert abs(abs(direct) - cos(angle / 2)) < 4e-16
    return dict(offset=offset, visibility_ratio=abs(direct), signed_pilot_phase=pilot)


def compare(data, p, C, f, g, listeners):
    faces = data["faces"]
    first, second = CENTRES[faces[0]]
    pilot, ep = star(p, C, f, first)
    meter, eg = star(p, C, g, second)
    (j,) = [j for j, z in enumerate(p["taps"]) if [z[0], z[3]] == data["partners"]]
    assert p["taps"][j][-1] == 1 and p["e"][j] == 3 and p["before"][j] == -3
    source = [3 * int(i == j) for i in range(len(C))]
    assert ep[j] == eg[j] == ep @ eg == 0
    powers = [trial["mean_change"] for trial in data["trials"]]
    colours = {v for trial in data["trials"] for v in trial["colours"]}
    avoid = set(data["partners"]) | colours
    for station in (pilot, meter):
        occupied = set(station["rim"] + station["neighbours"])
        assert occupied.isdisjoint(avoid)
        avoid.update(occupied)
    source_angles = incoming(p, C, source, f, g)
    sP, sG = source_angles[2]
    arms = [(3 * C[:, j]).tolist() for j in (f, g)]
    steps = [r.send.step(p, v) for v in arms]
    mark = r.magnetic(C, g, arms[0], steps[0])
    assert mark == r.magnetic(C, f, arms[1], steps[1]) > 0
    rays = [r.rays(p, z, avoid, *steps) for z in listeners]
    left, right = rays
    assert left["real"] == right["real"] and Q(left["imag_over_sqrt3"]) == -Q(
        right["imag_over_sqrt3"]
    )
    assert len({x for ray in rays for z in ray["contacts"] for x in z[:4:3]}) == 8
    angle = float(sG) / 6
    change = -(sin(angle / 2) ** 2)
    visibility = r.bounds.certificate(p, C, g)["visibility_trillionths"]
    results = []
    for u in visibility:
        v = u / 10**12
        x0 = v
        x1 = v * (1 + change)
        modes = [r.readout(x0, x1, float(mark) / 6, left, mix) for mix in (1, -1, 0)]
        y = r.readout(x0, x1, float(mark) / 6, right)
        assert modes[0]["display_turn"] == -y["display_turn"]
        assert (
            modes[0]["first_echo_delay"]
            == y["first_echo_delay"]
            > 0
            > modes[1]["first_echo_delay"]
        )
        assert (
            modes[0]["phase_change"]
            == modes[1]["phase_change"]
            == modes[2]["phase_change"]
            < 0
        )
        assert modes[2]["write_change"] == 0
        results.append(
            dict(
                visibility=v,
                forward=modes[0],
                inverse=modes[1],
                blocked=modes[2],
                normalized_gain=1 + change,
                source_only_current=1.5 * cos(r.H) * v * sin(angle) / 2,
            )
        )
    receivers = [data["partners"][0], first, second, *listeners]
    return dict(
        faces=faces,
        partners=data["partners"],
        mean_changes=powers,
        source_tap=p["taps"][j][:6],
        pilot=p["ids"][f],
        meter=p["ids"][g],
        stars=[pilot, meter],
        magnetic=[[str(v) for v in line] for line in source_angles],
        pilot_response=str(mark),
        no_lead_cosine_change=-(sin(float(source_angles[1][1]) / 12) ** 2),
        common_midpoint_cosine_change=(cos(angle / 2) - cos(-angle / 2)) / 2,
        separate_reference_cosine_change=-2 * sin(angle / 4) ** 2,
        clock_cosine_over_blank=change,
        pilot_phase=float(mark) / 6,
        passive=[passive(x, mark) for x in (sP, sG)],
        rays=rays,
        readings=results,
        clocks=hands(receivers, faces[0]),
    ), dict(**p, source=source, arms=arms, f=f, g=g)


def run(full=False):
    raw = (price.HERE / "readings.json").read_bytes()
    catalog = json.loads(raw)
    assert catalog["manifest_sha256"] == r.m.PIN
    if full:
        assert r.m.matches(price.HERE / "readings.json", price.run(True))
    terms = repair_terms(6, 0)
    assert all(
        sum(t.amplitude**2 for t in terms if t.flux == a) == Q(1, 2) for a in (0, 3)
    )
    pairs, patches, _ = r.m.source_data()
    items = []
    jobs = []
    for d in catalog["cases"]:
        (p,) = [
            p for pair, p in zip(pairs, patches, strict=True) if pair[:2] == d["faces"]
        ]
        assert p["complete"]
        P, G, *listeners = r.PANEL[d["faces"][0]]
        f, g = map(p["ids"].index, (P, G))
        item, job = compare(d, p, r.incidence(p), f, g, listeners)
        items.append(item)
        jobs.append(job)
    engine = json.loads((r.HERE / "readings.json").read_bytes())["engine_sha256"]
    if full:
        path = r.m.LDC / "sphere-field.js"
        assert sha256(path.read_bytes()).hexdigest() == engine
        r.collider(jobs)
        actual = json.loads(
            subprocess.check_output(
                ["node", str(HERE / "check.mjs"), str(path)],
                text=True,
                input=json.dumps(jobs),
            )
        )
        for item, rows in zip(items, actual, strict=True):
            assert [[str(Q(x)) for x in line] for line in rows] == item["magnetic"]
    return dict(
        release=r.m.RELEASE,
        run=r.m.RUN,
        manifest_sha256=r.m.PIN,
        engine_sha256=engine,
        source_sha256=sha256(raw).hexdigest(),
        cases=items,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run(args.full)
    if args.verify:
        assert r.m.matches(HERE / "readings.json", result)
        print("Verified both strict signals, the one-count lead and pilot reversal.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
