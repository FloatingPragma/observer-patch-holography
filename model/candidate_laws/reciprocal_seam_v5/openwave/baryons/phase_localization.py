"""Endpoint sign channels on the ten registered v5 guide seats."""

import argparse
import json
from collections import defaultdict
from functools import cache, lru_cache
from hashlib import sha256
from itertools import accumulate, pairwise
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from scipy.linalg import expm

from ... import dynamics as v5
from ...base import release
from ...base.electric import swap_term
from . import guide

HERE = Path(__file__).resolve().parent
OUT = HERE / "phase_localization.json"
MANIFEST = "cloud/receipts/level202-r13952/manifest.json"
SOURCES = (
    MANIFEST, "SPEC.md", "candidate.py", "dynamics.py",
    "base/release.py", "base/electric.py",
    "openwave/row_04/panel.py", "openwave/world/frames.py",
    "openwave/world/records.py", "research/holography/receivers/stream.py",
    "research/holography/receivers/assess.py", "research/holography/receivers/glue.py",
    "openwave/baryons/guide.py", "openwave/baryons/guide.json",
    "openwave/baryons/phase_localization_design.md",
)
SEATS = guide.PATH
OWNERS = sorted(SEATS)
INDEX = [OWNERS.index(x) for x in SEATS]
ARMS = {"registered": None, "early": 3, "late": 7}
A = "12" * 5
TRANSFER = "3452121543"
EXACT = 2**37  # four times the largest probability denominator
GRID = 2**60
TOL = 1e-10


def close(x, y):
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ArithmeticError("nonfinite")
    err = np.max(np.abs(np.asarray(x) - y))
    if err > TOL:
        raise ArithmeticError(f"absolute discrepancy {err}")
    return float(err)


def partner(word, depth):
    w = list(word)
    for j in (depth, 8 - depth):
        w[j], w[j + 1] = w[j + 1], w[j]
    return "".join(w)


def ordered(word):
    return tuple(int(word[SEATS.index(owner)]) for owner in OWNERS)


@lru_cache(maxsize=16384)
def cuts(word):
    return tuple(accumulate(v5.Q[int(x)] for x in word))


def instrument():
    if not __debug__:
        raise RuntimeError("Enable validation assertions")
    root = HERE.parents[1]
    hashes = {p: sha256((root / p).read_bytes()).hexdigest() for p in SOURCES}
    meta = json.loads((root / MANIFEST).read_bytes())
    assert hashes[MANIFEST] == "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
    tags = {k: meta[k] for k in ("job", "run", "release", "level", "seed", "shot")}
    assert list(tags.values()) == ["20261216-v5-r13952-02", "level202-r13952",
                                   "20261216-recorded-seam-v5", 202, 2026120202, 0]
    links, _, counts = guide.registration()
    assert links[1, 6] == 34 and set(links) == set(pairwise(range(10))) | {(1, 6)}
    ranks = [links[i, i + 1] for i in range(9)]
    assert ranks == [47, 23, 21, 29, 27, 25, 4, 5, 43]
    order = sorted(range(9), key=ranks.__getitem__)
    edges = [(SEATS[i], SEATS[i + 1]) for i in order]
    assert v5.Sector is release.Sector and v5.Q[:6] == (0, 1, 1, 1, 0, -3)
    sector = v5.Sector(edges, dict(zip(SEATS, map(int, A))), [i + 1 for i in order])
    layers = [[order[j] for j in layer] for layer in sector.layers]
    assert layers == [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
    schedules = {
        arm: [[b for b in layers[t % 4] if (b, t + 1) != (4, skip)]
              for t in range(7)] for arm, skip in ARMS.items()
    }
    return sector, {
        "campaign": tags, "sha256": hashes, "mounted": False,
        "seats": list(SEATS), "owner_indices": INDEX, "priority": ranks,
        "link_order": order, "opening_counts": counts, "appointments": layers,
        "exchange": schedules, "electric": [list(order) for _ in range(7)],
    }


def primary(words, order, z=1):
    """Apply the recorded pass to both columns together. No branch register."""
    a, b = words
    assert cuts(a) == cuts(b)
    field = tuple(cuts(a)[i] for i in order)
    # Recover the peer reading from its suffix and the fixed outgoing cut.
    for w in words:
        labels = ordered(w)
        outgoing = sum(v5.Q[x] for x in labels)
        for i, e in zip(order, field, strict=True):
            reverse = sum(v5.Q[labels[j]] for j in INDEX[i+1:]) - outgoing
            assert reverse == -e
            x, y = labels[INDEX[i]], labels[INDEX[i+1]]
            assert swap_term(y, x, reverse).flux == -swap_term(x, y, e).flux
    state = {}
    for w, c in zip(words, (1, z), strict=True):
        state.update({key: amp * c / np.sqrt(2)
                      for key, amp in v5.launch(ordered(w), field).items()})
    tape = ()
    for k, i in enumerate(order):
        x, y = INDEX[i:i + 2]
        state = v5.visit(state, (x, y, k))
        tape += ((x, y, 1, 1, None),)
    assert len(state) == 2
    for w, c in zip(words, (1, z), strict=True):
        close(state[ordered(w), field, tape], c / np.sqrt(2))
    return state


def grouped(v, size):
    return ([sum(v[i:i + size]) for i in range(0, len(v), size)],
            [sum(v[i::size]) for i in range(size)], v)


def record(laws, size, balls=False):
    """Rows are +1, -1, +i, -i, mixture. Scores are L, R, LR."""
    def encode(v):
        if balls:
            # The entire ball must round to one integer.
            j = (v * GRID + arb(1) / 2).floor().unique_fmpz()
            if j is None:
                raise ArithmeticError("undecidable rounding")
            return int(j)
        n = round(float(v) * EXACT)
        close(v, n / EXACT)
        return n

    rows = [[encode(x) for x in law] for law in laws]
    scores = []
    for i in (0, 2):
        s = []
        for p, q in zip(grouped(laws[i], size), grouped(laws[i + 1], size)):
            delta = [x - y for x, y in zip(p, q)]
            advantage = sum(map(abs, delta))
            if balls:
                best = sum(x.max(y) for x, y in zip(p, q)) / 2
                assert (best - (2 + advantage) / 4).contains(0)
            else:
                best = sum(map(max, p, q)) / 2
                close(best, (2 + advantage) / 4)
            s.append(encode((2 + advantage) / 4))
        scores.append(s)
    for law in laws:
        if balls:
            assert sum(law).contains(1)
        else:
            close(sum(law), 1)
    return {"laws": rows, "success": scores}


def two_colour(sector, info):
    order = info["link_order"]
    words = ["".join(str(w[i]) for i in INDEX) for w in sector.words]
    assert len(set(words)) == len(words) == 252
    assert all(sorted(w) == sorted(A) for w in words)
    assert all(f == tuple(i + 1 for i in order) for f in sector.fluxes)
    assert all(ordered(w) == owner_word for w, owner_word in zip(words, sector.words))
    assert sector.exterior == tuple(10 if x == SEATS[-1] else 0 for x in OWNERS)
    project = np.array([[w[0] + w[-1] == x for w in words]
                        for x in ("11", "12", "21", "22")], float)
    lookup = {w: i for i, w in enumerate(words)}

    @cache
    def layer(active):
        h = sector._generator(tuple(order.index(i) for i in active))
        return expm(-1j * h)

    eye = np.eye(len(words))
    runs = {}
    for arm, calendar in info["exchange"].items():
        matrices = [eye]
        for active in calendar:
            u = layer(tuple(active)) @ matrices[-1]
            close(u.conj().T @ u, eye)
            matrices.append(u)
        runs[arm] = matrices
    wait = np.exp(-1j * sum(i*i for i in range(1, 10)) / 108)
    close(layer(()), wait * eye)
    residual = 0.0

    def read(pair, u):
        a, b = (u[:, lookup[w]] for w in pair)
        mix = project @ ((abs(a)**2 + abs(b)**2) / 2)
        h = project @ (a.conj() * b)
        laws = [project @ (abs(a + z*b)**2 / 2) for z in (1, -1, 1j, -1j)]
        close(laws[0] - laws[1], 2*h.real)
        close(laws[2] - laws[3], -2*h.imag)
        close((laws[0] + laws[1]) / 2, mix)
        return record([*laws, mix], 2)

    witnesses, census = [], []
    for depth in range(4):
        pair = [A, partner(A, depth)]
        data = {arm: [read(pair, u) for u in run] for arm, run in runs.items()}
        paused = eye
        for _ in range(7):
            paused = layer(()) @ paused
            check = read(pair, paused)
            assert all(row == check["laws"][4] for row in check["laws"])
        for i, z in enumerate((1, -1, 1j, -1j)):
            state = primary(pair, order, z)
            # Direct native checks include count zero and both endpoint visits.
            for t in (0, 3, 7) if depth == 3 else (0,):
                result = v5.distribution(v5.release(state, sector.edges, t))
                dist = np.zeros(4)
                for (w, links), prob in result.items():
                    assert links == sector.fluxes[0]
                    dist[2*(w[INDEX[0]]-1) + w[INDEX[9]]-1] += prob
                target = np.array(data["registered"][t]["laws"][i]) / EXACT
                residual = max(residual, close(dist, target))
        witnesses.append({"words": pair, **data})
        cases = []
        for w in sorted(words):
            if any(w[k] == w[k+1] for k in (depth, 8-depth)):
                continue
            b = partner(w, depth)
            if w < b:
                primary((w, b), order)
                cases.append({"words": [w, b], **{
                    arm: read((w, b), run[7]) for arm, run in runs.items()}})
        assert len(cases) == 40
        census.append(cases)
    print(f"direct v5 endpoint max error {residual:.3g}")
    return {"denominator": EXACT, "witnesses": witnesses, "census7": census}


def transfer(info):
    pair = [TRANSFER, partner(TRANSFER, 3)]
    assert pair[1] == "3451212543"
    assert all("".join(sorted(w)) == "1122334455" and cuts(w)[-1] == 0 for w in pair)
    for z in (1, -1, 1j, -1j):
        primary(pair, info["link_order"], z)
    errors = []

    @cache
    def gate(a, b, e, paid):
        """First column of exp(-i H) on a right-oriented active bond."""
        moved = swap_term(a, b, e)
        f = moved.flux
        assert swap_term(b, a, -e).flux == -f
        r = arb.pi() / 4
        x, y = (arb(k*k) / 108 if paid else arb(0) for k in (e, f))
        d = (x - y) / 2
        omega = (d*d + r*r).sqrt()
        phase = acb(0, -r - (x+y)/2).exp()
        s = acb(0, omega.sin()/omega)
        stay, flip = phase*(omega.cos() - d*s), phase*r*s
        if paid and e != f:
            local = v5.Sector([(0, 1)], {0: a, 1: b}, [e])
            assert local.fluxes == ((e,), (f,))
            errors.append(close([complex(stay), complex(flip)], local.evolve(1)))
        return stay, flip

    @cache
    def wait(cost):
        return acb(0, -arb(cost)/108).exp()

    def evolve(state, active, paid):
        # On this tree word fixes links and all paths share one primary tape.
        if paid:
            idle = set(range(9)).difference(active)
            state = {w: v * wait(sum(cuts(w)[j]**2 for j in idle))
                     for w, v in state.items()}
        for j in active:
            out = defaultdict(acb)
            for w, amp in state.items():
                a, b = map(int, w[j:j+2])
                e = cuts(w)[j]
                if a == b:
                    out[w] += amp * (wait(e*e) if paid else 1)
                    continue
                other = w[:j] + w[j:j+2][::-1] + w[j+2:]
                assert cuts(other)[j] == e + v5.Q[b] - v5.Q[a]
                stay, flip = gate(a, b, e, paid)
                out[w] += amp*stay
                out[other] += amp*flip
            state = out
        return state

    def observe(a, b):
        mix, h = [arb(0)]*25, [acb(0)]*25
        for w in sorted(a.keys() | b.keys()):
            j = 5*(int(w[0])-1) + int(w[-1])-1
            x, y = a.get(w, acb(0)), b.get(w, acb(0))
            mix[j] += (abs(x)**2 + abs(y)**2)/2
            h[j] += x.conjugate()*y
        assert sum(h).contains(0)
        assert all(sum(abs(x)**2 for x in col.values()).contains(1) for col in (a, b))
        laws = [[p + (z*c).real for p, c in zip(mix, h)]
                for z in (1, -1, acb(0, 1), acb(0, -1))]
        return record([*laws, mix], 5, balls=True)

    def series(calendar, paid):
        a, b = ({w: acb(1)} for w in pair)
        result = [observe(a, b)]
        for active in calendar:
            a, b = (evolve(col, active, paid) for col in (a, b))
            result.append(observe(a, b))
        return result

    data = {"words": pair, "cuts": list(cuts(pair[0])), "denominator": GRID}
    for key, paid in (("full", True), ("price_free", False)):
        data[key] = {arm: series(cal, paid) for arm, cal in info["exchange"].items()}
    for w in pair:
        state = {w: acb(1)}
        energy = arb(sum(e*e for e in cuts(w)[:-1])) / 108
        for n in range(1, 8):
            state = evolve(state, [], True)
            assert (state[w] - acb(0, -n*energy).exp()).contains(0)
    paused = series([[] for _ in range(7)], True)
    assert all(row == paused[0] for row in paused)
    assert errors
    print(f"{len(errors)} unequal-charge blocks, max native error {max(errors):.3g}")
    return data


def build():
    sector, info = instrument()
    with ctx.workprec(192):
        return {"schema": "v5.endpoint.phase.1", "instrument": info,
                "two": two_colour(sector, info), "transfer": transfer(info)}


def save(result, path):
    with path.open("xb") as f:
        f.write(serialize(result))


def serialize(result):
    # One line per conditional table. No floating point receipt fields.
    text = json.dumps(result, allow_nan=False, separators=(",", ":"))
    text = text.replace('{"words":', '\n{"words":').replace('{"laws":', '\n{"laws":')
    return (text + "\n").encode()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", type=Path)
    args = cli.parse_args()
    if args.write and args.write.exists():
        cli.error("destination exists")
    result = build()
    if args.check:
        if OUT.read_bytes() != serialize(result):
            raise ValueError("receipt differs from native replay")
        print("Native replay and enclosed transfer agree")
    else:
        save(result, args.write)
