"""Local parity readings of an electric transfer before or after common free waits."""

import argparse
from cmath import exp as rotation, phase
from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, exp, log, sqrt
from pathlib import Path
from struct import Struct

from ..cuts import native, read as cuts
from .....row_14.transfer_clock import gate

HERE = Path(__file__).resolve().parent
BASE = native.HERE / "record.json"
EXTRA = 275671
SAMPLE = bytes.fromhex(
    "8ba3135100000000d5340400d6340400d4340400010101010a03020200ff36060606000017"
    "001100d18ff80aae0bcb0e0202ffffffffffffffffffffffffffffff09ffffffffffffff018000000400fdfd0201"
)
DIGEST = "63fa34abc61b8dfe847bcade3188068426b0f5d078d8ec947319c0d035315555"
PATHS = [
    [
        1360241580,
        1360241574,
        1360241575,
        1360241572,
        1360241592,
        1360241544,
        1360241547,
    ],
    [1360103516, 1360103519, 1360103518, 1360103513],
]


def expanded(full):
    """One extra row of the same release. cuts.measure(full) checks the original sample."""
    assert sha256(SAMPLE).hexdigest() == DIGEST
    raw = native.sample()
    row = {}
    cursor = 0
    for name, fmt in native.FORMATS.items():
        s = Struct(fmt)
        row[name] = s.unpack_from(SAMPLE, cursor)
        if full:
            folder = cuts.source.ARCHIVE / cuts.source.RUN / "material"
            with (folder / name).open("rb", buffering=0) as f:
                f.seek(s.size * EXTRA)
                assert f.read(s.size) == SAMPLE[cursor : cursor + s.size]
        cursor += s.size
    assert (
        cursor == len(SAMPLE)
        and row["core-mask.u8"] == (1,)
        and row["rows.u8"][47] == 1
    )
    raw[EXTRA] = row
    return raw


def dot(d, u):
    return sum(t * u.get(e, 0) for e, t in d.items())


def turns(u, p):
    """Signed sums on the verified face chart, using ascending-address shifts."""
    out = [0] * len(p["ids"])
    for t, a, b in zip(p["taps"], p["left"], p["right"], strict=True):
        i, j = t[0], t[3]
        val = u.get((i, j), 0) - u.get((j, i), 0)
        if val:
            assert a >= 0 and b >= 0
            out[a] += val
            out[b] -= val
    return out


def angle(reference, biased):
    """Infer rotation on the principal branch from two parity probability pairs."""

    def visibility(pair):
        a, b = pair
        value = complex(8 * a - 4, 8 * b - 4)
        if not abs(value):
            raise ValueError("Timing mark erased")
        return value

    return phase(visibility(biased) * visibility(reference).conjugate())


def direct_ports(sign, central, h, kappa):
    """Absolute Gauss reference, first free wait. Both local orders are counted."""
    ports = []
    for charge in (central, central - 4):
        g = rotation(-1j * float(h * (3 + 2 * sign * charge) / (2 * kappa)))
        ports.append([round(0.5 + x / 8, 12) for x in (g.real, g.imag)])
    return ports


def follow(data, w, path, p):
    inside = set(w["inside"])
    rows, links, _ = native.links(data, inside)
    cut = [(a, b) for a, _, _, b, _, _ in w["cut"]]
    sign = w["charged"]["raw_charge"] // 3
    central = sum(rows[x]["electric.i8"][6] for x in inside)
    setup = [(a, b) for a, _, _, b, _, _ in w["preparation"]]
    assert all(x not in inside and y not in inside for x, y in setup)
    det = w["detour_path"]
    longer = gate.path_word(det) + [e for e in cut if e != (det[0], det[-1])]
    preload = gate.path_word(path)
    edges = sorted(set(tuple(sorted(e)) for e in setup + cut + longer + preload))
    assert all(e in links for e in edges)
    raw = {x: native.label(x, rows[x]) for e in edges for x in e}
    empty = dict.fromkeys(edges, 0)
    labels, _ = gate.apply(raw, empty, setup)
    assert all(gate.Q[labels[y]] - gate.Q[labels[x]] == sign for x, y in cut)
    moved, u = gate.apply(labels, empty, preload)
    assert {x for x in labels if moved[x] != labels[x]} == {path[0], path[-1]}
    assert {path[0], path[-1]}.isdisjoint(x for e in cut for x in e)
    assert path[0] in inside and path[-1] not in inside
    assert gate.Q[moved[path[0]]] - gate.Q[labels[path[0]]] == -4
    # The third link at 77348 is outside the taps. Its incidence vanishes
    # by the complete gradient and the two known crossing columns.
    taps = {tuple(sorted((v[0], v[3]))) for v in p["taps"]}
    gradient = {tuple(sorted((x, y))): sign * (1 if x < y else -1) for x, y in cut}
    assert len(gradient.keys() - taps) <= 1 and not any(turns(gradient, p))
    assert not (u.keys() - taps - gradient.keys())
    bias = turns(u, p)
    modes = []
    for name, word in [("charged", cut), ("detour", longer)]:
        after, d = gate.apply(labels, empty, word)
        shifted, d2 = gate.apply(moved, empty, word)
        assert d == d2 == {(a, b): z for a, b, z in w[name]["writes"]}
        assert shifted == gate.apply(after, empty, preload)[0]
        assert not (d.keys() - taps - gradient.keys())
        if name == "charged":
            assert d == gradient
        else:
            assert dot(gradient, d) == 3 and dot(d, d) == 9
        response = turns(d, p)
        assert [[i, v] for i, v in zip(p["ids"], response, strict=True) if v] == w[
            name
        ]["turns"]
        cross = dot(d, u)
        k = sum(
            F(6 * t * b, a)
            for t, b, a in zip(response, bias, p["corners"], strict=True)
        )
        # One and two copies of the electric factor. No unknown field mean enters.
        h = F(1, 3)
        angles = [-h * m / cuts.source.KAPPA for m in [cross, 2 * cross - h * h * k]]
        if name == "charged":
            ports = direct_ports(sign, central, h, cuts.source.KAPPA)
            assert abs(angle(*ports) - angles[0]) < 2e-11
        modes.append(
            dict(
                path=name,
                overlap=cross,
                turn_product=str(k),
                rotation=list(map(str, angles)),
            )
        )
    return dict(
        faces=w["faces"],
        cut_sign=sign,
        inside_charge=central,
        balanced_direct_work=str(F(3 + 2 * sign * central, 2 * cuts.source.KAPPA)),
        balanced_direct_positive_parities=ports,
        preload=path,
        readings=modes,
    )


def decode(sign, short, detour, cross, k):
    """Only the measured unwrapped rotations and the signed charge/face sums."""
    if not short or not detour[0] or not k or not cross:
        raise ValueError("Unresolved angle or turn")
    c = short / (8 * sign)
    step2 = (2 - detour[1] / detour[0]) * cross / k
    if not (c > 0 and step2 > 0):
        raise ValueError("Inconsistent signs")
    return dict(isolated_product=str(3 * c), step_squared=str(step2))


def resolution(trials=2**24):
    # Bound on the c5 contrast after two waits. 32 randomized parity banks.
    floor = exp(-4 * sqrt(12) * 6 / 648)
    eps = sqrt(log(2 * 32 / 0.01) / (2 * trials))
    err = 2 * asin(8 * sqrt(2) * eps / floor)
    return dict(
        trials_per_bank=trials,
        contrast_floor=round(floor - 1e-9, 9),
        probability_margin=round(eps + 1e-9, 9),
        rotation_margin=round(err + 1e-9, 9),
    )


def record(full=False):
    raw = BASE.read_bytes()
    base = cuts.measure(full)
    assert json.loads(raw) == base
    data = expanded(full)
    _, patches, _ = cuts.source.source_data()
    results = []
    for src, path in zip(base["cases"], PATHS, strict=True):
        r = follow(data, src, path, patches[src["row"]])
        d, t = r["readings"]
        short = list(map(F, d["rotation"]))
        assert short[1] == 2 * short[0]
        r["inferred"] = decode(
            r["cut_sign"],
            short[0],
            list(map(F, t["rotation"])),
            t["overlap"],
            F(t["turn_product"]),
        )
        results.append(r)
    return dict(
        release=base["release"],
        run=base["run"],
        manifest_sha256=base["manifest_sha256"],
        shot=base["shot"],
        cuts_sha256=sha256(raw).hexdigest(),
        extra_row=EXTRA,
        extra_sha256=DIGEST,
        cases=results,
        forecast=resolution(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--full", action="store_true")
    print(json.dumps(record(cli.parse_args().full), indent=2))
