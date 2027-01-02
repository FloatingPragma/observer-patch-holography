"""Measure aperture moments before top-up from signed books. See TRACE_MOMENT.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "moments.py"))
LOAD = run_path(str(HERE / "load.py"))
R = run_path(str(HERE / "radial.py"))
G = R["G"]
ORIGINS = (1338, 1116, 1580)


def reading(books, rev, links, inner, rim, X):
    # Each observer reports two doors. Only the pooled complete-turn
    # count enters the new measurement. The rim reports all signed words.
    doors = []
    turns = 0
    for u in sorted(inner):
        issues = [w % 8 for w in books[u] if w % 8 < 3]
        if not issues:
            assert not any(books.values())
            doors.append([u, 0, 0])  # empty residue, arbitrary origin
            continue
        turns += len(issues) // 3
        doors.append([u, issues[0], (issues[-1] + 1) % 3])
    signed = [[u, books[u].hex()] for u in sorted(rim)]
    _, _, w = M["read"]((signed, doors), rev, links, inner, rim)
    raw = sum(n * G["norm"](X[u]) for u, n in w.items())
    trace = raw - 3 * turns
    return M["moments"](w, X), trace, turns, raw, M["sweep"](w, links, inner, rim)


def weights(points, distances):
    # 26 times each clipped weight, 52 times the opposite-shift contrast.
    values = tuple(
        sum(n * max(0, 169 - d[u]) for u, n in points.items()) for d in distances
    )
    return values, 2 * values[0] - values[1] - values[2]


def switches(links, inner, rim, centres, X, q, mu, turns, raw):
    # The active sites of the first even service are visible by net posting.
    assert all(u % 2 == 0 and q[u] in (0, 3) for u in centres)
    assert all(u % 2 == 1 for u in inner - centres)
    assert all(set(links[u]) <= inner - centres for u in centres)
    split = {u for u in centres if not q[u]}
    assert len(split) == 29
    # At odd workers subtract the initial payments replaced by grants.
    fixed = q.copy()
    for u in centres:
        fixed[u] = 0
    for u in split:
        fixed.subtract(links[u])
    assert min(fixed.values()) == 0 and +fixed == Counter({1739: 7})
    for all_split in (False, True):
        changed = fixed.copy()
        for u in centres:
            if all_split:
                changed.update(links[u])
            else:
                changed[u] += 3
        assert M["sweep"](changed, links, inner, rim) == mu
        j = turns + len(split) - (len(centres) if all_split else 0)
        trace = sum(n * G["norm"](X[u]) for u, n in changed.items())
        assert trace == raw - 3 * j
        assert (j, trace) == ((3364, 7420) if all_split else (3424, 7240))


def check():
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LOAD["DIGEST"]
    _, links, hand, _, _ = R["read"]()
    plan = run_path(str(HERE / "acquire_profiles.py"))
    _, _, centres, _ = plan["design"](G, links)
    inner = centres | {v for u in centres for v in links[u]}
    rim = {v for u in inner for v in links[u]} - inner
    assert len(centres) == 60 and len(inner) == 145 and len(rim) == 50

    X, depth = G["chart"](links, ORIGINS[0], 22)
    assert [X[u] for u in ORIGINS] == [(0, 0), (0, 2), (0, -2)]
    distances = [
        {u: G["norm"](G["add"](x, X[c], -1)) for u, x in X.items()} for c in ORIGINS
    ]
    for d in distances:
        assert sum(t <= 169 for t in d.values()) == 406
        assert min(d[u] for u in X if depth[u] == 21) >= 196
        assert max(d[u] for u in inner) <= 112
        assert all(sum(d[v] for v in links[u]) == 3 * d[u] + 3 for u in inner)

    result = {}
    for rev, (flag, trials) in zip((False, True), json.loads(raw), strict=True):
        assert rev == flag
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        observed = {}
        for radius, name, rows, _ in trials:
            before = dict.fromkeys(links, b"")
            after = before.copy()
            for u, n, word in rows:
                book = bytes.fromhex(word)
                before[u], after[u] = book[:n], book[n:]
            harmonic, trace, turns, cross, mu = reading(
                before, rev, links, inner, rim, X
            )
            total, _, b, _, _ = harmonic
            center = 169 * total - trace
            predicted = (center, center - 3 * total + 3 * b, center - 3 * total - 3 * b)

            # Compare with all local balances without loading the grant menu.
            paid, lost = LOAD["contacts"](before, links, slots, hand, Counter())
            net = Counter({u: 2 * paid[u] - len(book) for u, book in before.items()})
            q, held = +net, -net
            assert q.keys() <= inner and held.keys().isdisjoint(inner)
            assert all(n == 1 for n in held.values())
            assert M["moments"](q, X) == harmonic
            assert M["sweep"](q, links, inner, rim) == mu
            assert sum(d * distances[0][u] for u, d in q.items()) == trace
            assert weights(q, distances) == (predicted, 6 * total)
            assert sum(held.values()) + lost == total

            # The discharging job is a held check on the pre-top-up count.
            seats = set(inner)
            for _step in range(radius):
                seats |= {v for u in seats for v in links[u] if v in links}
            seats = {v for v in seats - inner if v % 2 == 0}
            jobs = {v for v in seats if after[v] and after[v][0] % 8 < 3}
            assert jobs == held.keys()
            LOAD["contacts"](after, links, slots, hand, paid)
            stored = sum(distances[0][u] for u in held)
            values, contrast = weights(held, distances)
            key = radius, name
            row = (
                total,
                turns,
                cross,
                trace,
                predicted,
                len(jobs),
                stored,
                values,
                contrast,
            )
            observed[key] = q, held, harmonic
            if not rev:
                print(*key, row)
            assert result.setdefault(key, row) == row
            if key == (9, "north"):
                assert [sum(d[u] > 169 for u in held) for d in distances] == [
                    50,
                    55,
                    50,
                ]
                switches(links, inner, rim, centres, X, q, mu, turns, cross)

        q, h, base = observed[9, "north"]
        small, s, low = observed[9, "low"]
        moved, t, shift = observed[9, "inside"]
        delta = M["difference"](base, low)
        assert [u for u in inner if M["harmonic"](X[u]) == delta] == [1739]
        assert M["identify"](M["difference"](shift, base), inner, X) == (1739, 1574)
        assert q == small + Counter([1739]) and moved == small + Counter([1574])
        assert h == t == s + Counter([1350])
        assert [d[1350] for d in distances] == [147, 144, 156]

    assert result == {
        (9, "blank"): (0, 0, 0, 0, (0, 0, 0), 0, 0, (0, 0, 0), 0),
        (9, "north"): (
            187,
            3395,
            17512,
            7327,
            (24276, 23589, 23841),
            187,
            23433,
            (9425, 9513, 9602),
            -265,
        ),
        (9, "inside"): (
            187,
            3400,
            17493,
            7293,
            (24310, 23641, 23857),
            187,
            23433,
            (9425, 9513, 9602),
            -265,
        ),
        (9, "low"): (
            186,
            3391,
            17457,
            7284,
            (24150, 23484, 23700),
            186,
            23286,
            (9403, 9488, 9589),
            -271,
        ),
        (7, "north"): (
            187,
            3562,
            18013,
            7327,
            (24276, 23589, 23841),
            183,
            22404,
            (9425, 9535, 9615),
            -300,
        ),
        (7, "inside"): (
            187,
            3563,
            17982,
            7293,
            (24310, 23641, 23857),
            182,
            22221,
            (9425, 9535, 9615),
            -300,
        ),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
