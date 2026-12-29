"""Three oriented faces at D, measured immediately on either side of each payment.

Each face derives from paid next-door challenges at its six sites. Source and
payee prices independently locate a signed increment on the joined calibration.
The target's ready door enters both calculations. The face difference recovers
a completed payment under the measured single-payment condition.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "face_deposit.py"))
JOIN = BASE["JOIN"]
D, B, N, X = (JOIN[k] for k in ("D", "B", "N", "X"))
peers, load = BASE["peers"], BASE["load"]


def geometry():
    faces = []
    for outgoing in peers(D):
        ring = [D, outgoing]
        for _ in range(5):
            u = ring[-1]
            k = peers(u).index(ring[-2])
            ring.append(peers(u)[(k + 1) % 3])
        assert ring.pop() == D and len(set(ring)) == 6
        faces.append(ring)
    assert len({u for f in faces for u in f}) == 13
    return faces


def contribution(face, u, door):
    if u not in face:
        return 0
    i = face.index(u)
    a = peers(u).index(face[i - 1])
    b = peers(u).index(face[(i + 1) % len(face)])
    assert (b - a) % 3 == 1
    return int(a < door) - int(b < door)


def survey(faces, state):
    return tuple(sum(contribution(f, u, state[u][1]) for u in f) for f in faces)


def contact(state, u, v):
    n, k = state[u]
    m, receiving_door = state[v]
    assert n >= 2 and peers(u)[k] == v
    return state | {u: (n - 1, (k + 1) % 3), v: (m + 1, receiving_door)}


def ticket(u, v):
    return [u, v, peers(u).index(v), JOIN["J"]["COLD"]["from_payer"](u, v)]


def reachable(faces, state, knobs):
    # Sum the independently adjustable contribution of each unused door.
    frozen = tuple(
        sum(contribution(f, u, state[u][1]) for u in f if u not in knobs) for f in faces
    )
    acc = {frozen}
    for u in knobs:
        shifts = {tuple(contribution(f, u, k) for f in faces) for k in range(3)}
        acc = {
            tuple(x + y for x, y in zip(a, b, strict=True)) for a in acc for b in shifts
        }
    return acc


def verify(data):
    faces = geometry()
    assert data["faces"] == faces and set(data) == {
        "faces",
        "knobs",
        "settings",
        "rows",
    }
    knobs = data["knobs"]
    sites = {u for f in faces for u in f}
    assert len(set(knobs)) == len(knobs) == 7
    assert set(knobs) <= sites - {D, *peers(D)} and all(
        sum(u in f for f in faces) == 1 for u in knobs
    )
    levels = {k: tuple(t) for k, t in data["settings"].items()}
    assert levels == {"low": (2, 1, 2), "high": (2, 2, 4)}
    ref = load(HERE / "paired_star.json.gz")["trials"]
    weights = JOIN["verify"](load(HERE / "joined.json.gz"))
    seen = set()
    attainable = []
    strata = defaultdict(list)
    for sense in (-1, 1):
        for case in ("flight", "last"):
            original = ref[f"{sense}/{case}"]
            raw = original["prefixes"]["at_D"]
            path = BASE["REC"]["decode_prefix"](raw, original["start"])
            assert path[-2:] == [B, D] and set(knobs).isdisjoint(path)
            for i, v in enumerate(peers(D)):
                ranges = []
                fixed = []
                for name, field in levels.items():
                    key = f"{sense}/{case}/{name}/{i}"
                    row = data["rows"][key]
                    seen.add(key)
                    assert row["start"] == original["start"]
                    assert row["prefixSHA256"] == sha256(bytes.fromhex(raw)).hexdigest()
                    assert row["arrive"] == ticket(B, D) and row["pay"] == ticket(D, v)
                    first, at, last = (
                        JOIN["FLUX"]["priced"](row[k], sites)
                        for k in ("before", "available", "after")
                    )
                    assert at == contact(first, B, D) and last == contact(at, D, v)
                    assert (
                        first[D] == (1, i)
                        and at[D] == (2, i)
                        and last[D] == (1, (i + 1) % 3)
                    )
                    assert at[v][1] == last[v][1]
                    assert (
                        row["knobs"]
                        == [first[u][1] for u in knobs]
                        == [at[u][1] for u in knobs]
                    )
                    ranges.append(reachable(faces, at, knobs))
                    fixed.append({u: val for u, val in at.items() if u not in knobs})
                    a, b, c = tuple(survey(faces, s) for s in (first, at, last))
                    assert b == field
                    for j, f in enumerate(faces):
                        for x, y, edge in ((a, b, [B, D]), (b, c, [D, v])):
                            assert y[j] - x[j] == BASE["face_change"](
                                f, BASE["flow"](edge)
                            )
                    val = JOIN["value"]
                    arrived = val(D, at[D], weights) - val(D, first[D], weights)
                    remnant = val(D, last[D], weights) - val(D, first[D], weights)
                    delivered = weights[v] * (last[v][0] - at[v][0])
                    assert arrived == -1 and remnant + delivered == arrived
                    signature = tuple(y - x for x, y in zip(b, c, strict=True))
                    db, _, dx = signature
                    assert delivered == arrived + dx - db and remnant == db - dx
                    assert c[0] == {B: 1, N: 2, X: 3}[v]
                    strata[sense, case, name].append(
                        (a, b, i, v, signature, remnant, delivered)
                    )
                assert fixed[0] == fixed[1] and ranges[0] == ranges[1]
                attainable.append(ranges[0])
    assert set(data["rows"]) == seen and len(seen) == 24
    common = set.intersection(*attainable)
    assert common == {(2, j, k) for j in (1, 2) for k in (2, 3, 4)}
    assert levels["low"] == min(common) and levels["high"] == max(common)
    assert len(strata) == 8
    for trials in strata.values():
        # Conditioning even on the preceding survey, the source, and the
        # signed increment leaves each door represented once in this menu.
        assert len({(a, b) for a, b, *_ in trials}) == 1
        assert [i for _, _, i, *_ in trials] == [0, 1, 2]
        assert [v for _, _, _, v, *_ in trials] == [B, N, X]
        assert [t[4] for t in trials] == [(-1, 1, 0), (0, -1, 1), (1, 0, -1)]
        residual = [t[5] for t in trials]
        assert residual == [-1, -1, 2] and sum(residual) == 0
        assert [t[6] for t in trials] == [0, 0, -3]
        assert F(sum(r * r for r in residual), 3) == 2
        assert max(Counter(t[3] for t in trials).values()) == 1
    return common


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "incident_faces.json.gz"))
    print(
        "Each incident face triple admits all three exits. The first post-payment face reads 1, 2, 3 at B, N, X."
    )
    print(
        "The payee's signed increment is −1 + ΔF_X − ΔF_B, giving 0, 0, −3 at B, N, X."
    )
