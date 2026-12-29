"""Cross the first optical payout with independently priced incident face readings."""

from collections import Counter
from dataclasses import replace
from functools import cache
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE / "first_handoff.py"))
LAB, DRIVE, EXP, D, B, ORIGINAL = (
    PREV[k] for k in ("LAB", "DRIVE", "EXP", "D", "B", "OPTICAL")
)
PEERS = LAB["peers"]
DECODE = run_path(str(HERE.parent / "recoil_spectrum/read.py"))["decode_prefix"]
ARMS = tuple(product((1, -1), ("flight", "last")))


def face(second):
    u, v = D, second
    cycle = []
    while not cycle or (u, v) != (D, second):
        assert u not in cycle
        cycle.append(u)
        nn = PEERS(v)
        u, v = v, nn[(nn.index(u) + 1) % 3]
    assert len(cycle) == 6
    return tuple(cycle)


FACES = tuple(face(v) for v in PEERS(D))
SITES = sorted(set().union(*FACES))


@cache
def reference(sense, case):
    start = 1940 if case == "flight" else B
    raw = ORIGINAL["trials"][f"{sense}/{case}"]["prefixes"]["at_D"]
    path = DECODE(raw, start)
    assert path[-2:] == [B, D]
    return raw, path, Counter(path[:-1])


def contribution(f, u, door):
    i = f.index(u)
    nn = PEERS(u)
    prev, nxt = nn.index(f[i - 1]), nn.index(f[(i + 1) % len(f)])
    assert (nxt - prev) % 3 == 1
    return int(prev < door) - int(nxt < door)


def knobs():
    # Private face vertices only, at least two bonds from D, and untouched by
    # any enrolled science ticket, so their opening choices survive to incidence.
    visited = set().union(*(reference(s, c)[1] for s, c in ARMS))
    return [
        [
            u
            for u in f
            if u not in visited
            and u not in PEERS(D)
            and sum(u in face for face in FACES) == 1
        ]
        for f in FACES
    ]


def profiles(width):
    groups = knobs()
    assert all(groups) and len(set(sum(groups, []))) == sum(map(len, groups))
    profiles = {}
    for sense, case in ARMS:
        mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
        _, _, pays = reference(sense, case)
        ready = {u: (int(mesh.hand[ids[u]]) + pays[u]) % 3 for u in SITES}
        for door in range(3):
            ready[D] = door
            menu = []
            for f, group in zip(FACES, groups, strict=True):
                fixed = sum(contribution(f, u, ready[u]) for u in f if u not in group)
                choices = {}
                for turns in product(range(3), repeat=len(group)):
                    total = fixed + sum(
                        contribution(f, u, k) for u, k in zip(group, turns, strict=True)
                    )
                    choices.setdefault(total, turns)
                menu.append(choices)
            profiles[sense, case, door] = menu
    common = [
        set.intersection(*(set(m[i]) for m in profiles.values())) for i in range(3)
    ]
    assert all(common)
    low, high = tuple(map(min, common)), tuple(map(max, common))
    assert low != high
    return groups, {"low": low, "high": high}, profiles


def forecast(f, panel):
    return sum(contribution(f, u, (panel[u][0] or [panel[u][2]])[0][0]) for u in f)


def trial(width, sense, case, door, target, knobs, turns):
    mesh, ids, starts = DRIVE["mount"](width, sense, case, "V-first")
    hands = mesh.hand.copy()
    hands[ids[D]] = door
    for u, k in zip(knobs, turns, strict=True):
        hands[ids[u]] = k
    cold = LAB["SP"]["Settlement"](replace(mesh, hand=hands)).advance()
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    funds = [ids[u] for u in starts]
    raw, route, _ = reference(sense, case)
    bank = LAB["reserve"](cold, funds)
    LAB["admit"](bank, funds, limit=len(raw) // 4 - 1 + starts[0] % 2)

    def prices():
        return {u: EXP["assay"](bank, ids, u) for u in SITES}

    before = prices()
    arrive = PREV["one"](bank, ids, B, D)
    science = LAB["book"](bank)
    actual = DRIVE["READ"]["path_of"](science, starts[0])
    assert actual == route and EXP["RIG"]["serialize"](science, actual) == raw
    assert not set(knobs).intersection(actual)
    available = prices()
    assert tuple(forecast(f, available) for f in FACES) == target
    pay = PREV["one"](bank, ids, D, PEERS(D)[door])
    return dict(
        start=starts[0],
        prefixSHA256=hashlib.sha256(bytes.fromhex(raw)).hexdigest(),
        knobs=turns,
        arrive=arrive,
        pay=pay,
        before=before,
        available=available,
        after=prices(),
    )


def take(width):
    groups, settings, mounts = profiles(width)
    flat = sum(groups, [])
    rows = {}
    for (sense, case, door), menu in mounts.items():
        for label, target in settings.items():
            turns = [
                k for choices, t in zip(menu, target, strict=True) for k in choices[t]
            ]
            rows[f"{sense}/{case}/{label}/{door}"] = trial(
                width, sense, case, door, target, flat, turns
            )
    return dict(faces=FACES, knobs=flat, settings=settings, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "incident_faces.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars reproduced the 24 first payments, face panels and matched optical ticket commitments.",
        data["settings"],
    )
