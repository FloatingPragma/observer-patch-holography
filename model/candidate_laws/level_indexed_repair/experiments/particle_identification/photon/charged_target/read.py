"""Read ordinary payments, the two field panels and the calibrated target inventory."""

from collections import Counter, defaultdict, deque
from functools import cache
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
GEOM = runpy.run_path(str(PI / "levels.py"))
CHARGE = runpy.run_path(str(PI / "charge/read.py"))
FIELD = runpy.run_path(str(HERE.parent / "field_release/read.py"))
T, B, A, SWITCH = 32676884, 32676891, 32676979, 32676988


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


@cache
def neighbours(u):
    links = []
    for side in range(3):
        v, back = GEOM["door"](202, u, side)
        assert GEOM["door"](202, v, back) == (u, side)
        links.append(v)
    return tuple(links)


def working(u):
    return not GEOM["drains"](202, u)


@cache
def inbound(u):
    return tuple(v for v in sorted(neighbours(u)) if working(v))


def path_of(history, start):
    sent = Counter()
    got = Counter()
    by_site = defaultdict(deque)
    for name, raw in history.items():
        u = int(name)
        for w in bytes.fromhex(raw):
            if w < 3:
                v = neighbours(u)[w]
                sent[u, v] += 1
                by_site[u].append(v)
            else:
                assert 3 <= w < 6
                got[inbound(u)[w - 3], u] += 1
    assert sent == got
    path = [start]
    while by_site[path[-1]]:
        path.append(by_site[path[-1]].popleft())
    assert len(path) - 1 == sum(sent.values())
    return path


def panel(p, reporters, faces, offsets):
    choices = {}

    def result(u, ticket):
        issue, receipt = ticket
        v = neighbours(u)[issue]
        assert 0 <= issue < 3
        assert receipt == (inbound(v).index(u) + 3 if working(v) else None)
        return issue

    for u, ticket in zip(reporters, p["ballots"], strict=True):
        choices[u] = result(u, ticket)
    holdings = {}
    for name in p["prices"]:
        u = int(name)
        tasks = p["prices"][str(u)]
        assert tasks[-2] is None and tasks[-1] is not None
        choices_paid = [result(u, t) for t in tasks if t is not None]
        assert choices_paid == [(choices[u] + j) % 3 for j in range(len(choices_paid))]
        # Each optional payment up to refusal consumes one stock, and the
        # successful single top-up after refusal proves exactly one resident then.
        holdings[u] = len(choices_paid)
    flux = []
    for face in faces:
        f = 0
        for i, u in enumerate(face):
            h = choices[u]
            left = neighbours(u).index(face[i - 1])
            right = neighbours(u).index(face[(i + 1) % len(face)])
            assert (right - left) % 3 == 1
            f += int(left < h) - int(right < h)
        flux.append(f)
    return tuple(flux), holdings, {u: offsets[u][choices[u]] for u in offsets}


def residual(old, new, q, stock):
    _, _, a = old
    _, _, b = new
    return {
        u: (b[u] - a[u] + q.get(u, 0) * stock[u]) % 3
        for u in a
        if (b[u] - a[u] + q.get(u, 0) * stock[u]) % 3
    }


def check(data, donor=None):
    launch = B if donor is None else donor
    tested = (T, B) if donor is None else (T, A, B)
    guide = load(HERE / "guide.json.gz")
    old = load(HERE.parent / "field_release/books.json.gz")
    charge = load(PI / "charge/books.json.gz")
    q, offsets = CHARGE["calibrate"](charge)
    faces = old["faces"]
    reporters = data["reporters"]
    assert sorted(set(offsets).union(*faces)) == reporters
    assert (
        len(set(guide)) == len(guide) == 5148
        and guide[:2] == [160, 167]
        and guide[65] == 161
        and guide[-1] == B
    )
    assert not set(guide) & q.keys() and all(
        working(v) and v in neighbours(u) for u, v in zip(guide, guide[1:])
    )
    assert q[T] == 1 and all(q.get(v, 0) == 0 for v in neighbours(T))
    assert not (set(neighbours(32676887)) - {u for u, v in q.items() if v == 1})
    if donor == A:
        assert guide[-4:] == [SWITCH, 32676965, 32676874, B]
        guide = guide[: guide.index(SWITCH) + 1] + [A]
        assert (
            A in neighbours(SWITCH) and T in neighbours(A) and not set(guide) & q.keys()
        )
    rows = data["trials"]
    assert len(rows) == 24
    witnesses = {-1: 32676887, 0: B, 1: 32676979}
    lengths = {}
    for turn in (1, -1):
        prefix = path_of(old["runs"][f"{turn}/flight"][0]["history"], 1940)
        assert prefix[-2:] == [417, 160] and not set(prefix) & q.keys()
        lengths[turn] = len(prefix) - 1 + len(guide) + 1
        baseline = old["runs"][f"{turn}/blank"][0]
        original = old["runs"][f"{turn}/flight"][0]
        blankfield = tuple(
            FIELD["face_read"](face, baseline, old["rosters"]) for face in faces
        )
        realfield = tuple(
            FIELD["face_read"](face, original, old["rosters"]) for face in faces
        )
        assert (
            tuple(b - a for a, b in zip(blankfield, realfield))
            == {1: (-2, 2), -1: (4, 1)}[turn]
        )
        for sign in (-1, 0, 1):
            blank = rows[f"{turn}/{sign}/blank"]
            assert not blank["science"]
            start = panel(blank["panel"], reporters, faces, offsets)
            assert (
                start[0] == blankfield
                and start[1] == dict.fromkeys(tested, 1)
                and (1 + start[2][T]) % 3 == sign % 3
            )
            for arm in ("flight", "miss", "direct"):
                trial = rows[f"{turn}/{sign}/{arm}"]
                path = path_of(trial["science"], launch if arm == "direct" else 1940)
                terminal = panel(trial["panel"], reporters, faces, offsets)
                assert terminal[0] == (blankfield if arm == "direct" else realfield)
                if arm == "miss":
                    assert (
                        path == prefix[: prefix.index(2011) + 1]
                        and trial["inlet"] is None
                    )
                    assert not residual(start, terminal, q, Counter())
                    assert terminal[1] == start[1]
                    continue
                expected = (prefix + guide[1:] if arm == "flight" else [launch]) + [
                    T,
                    witnesses[sign],
                ]
                assert path == expected
                incident = panel(trial["inlet"], reporters, faces, offsets)
                assert incident[0] == terminal[0] and incident[1] == {
                    u: 1 + int(u == T) for u in tested
                }
                assert terminal[1] == {u: 1 + int(u == witnesses[sign]) for u in tested}
                # In the funded bank there is precisely one extra stock unit.
                # Its location follows independently from the paired science words.
                assert residual(start, incident, q, Counter({T: 1})) == {
                    T: 1,
                    launch: 2,
                }
                assert residual(start, terminal, q, Counter({witnesses[sign]: 1})) == {
                    T: 1,
                    launch: 2,
                }
                assert (q[T] * terminal[1][T] + terminal[2][T]) % 3 == (sign + 1) % 3
    return lengths


def main():
    primary = load(HERE / "books.json.gz")
    held = load(HERE / "held.json.gz")
    counts = check(primary)
    assert counts == {1: 5165, -1: 5167} and check(held[str(B)], B) == counts
    assert check(held[str(A)], A) == {1: 5163, -1: 5165}
    old_target = load(
        PI
        / "joint/target_sign/transport/interference/retained/readiness/ingress/books.json.gz"
    )
    for priority in old_target:
        for row in priority["cases"]:
            sign = row["sign"]
            for donor in (A, B):
                payer, status, words = row["arms"][str(donor)]["outgoing"]
                assert (payer, status) == (T, 0)
                payee = neighbours(T)[bytes.fromhex(words[str(T)])[0]]
                assert payee == {-1: 32676887, 0: B, 1: A}[sign] and str(payee) in words
    # The held instrument physically presets A toward T on both lead choices.
    # Within one turn and one target sign, the local target's two-word response
    # agrees with the corresponding one-link substitute on each incoming side.
    for donor, d in held.items():
        for turn in (-1, 1):
            for sign in (-1, 0, 1):
                key = f"{turn}/{sign}/"
                assert (
                    d["trials"][key + "flight"]["science"][str(T)]
                    == d["trials"][key + "direct"]["science"][str(T)]
                )
    print(
        "1940 to target's first response: 5165/5167 paid contacts through B; 5163/5165 on held A."
    )
    print(
        "All three target signs select their earlier calibrated outputs, for either optical circulation or direct incidence."
    )
    print(
        "Optical miss retains both field contrasts with a silent target. The direct pulse retains the target contrast with both faces dark."
    )
    print(
        "All live cuts: the 85-reporter inventory gives +1 at target and -1 at its incident payer; zero total."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
