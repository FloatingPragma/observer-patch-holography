"""Read all local door surveys and infer what a six-landmark spatial fit requires."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def payments(raw, roster):
    sent, got, loss = Counter(), Counter(), Counter()
    for name, word in raw.items():
        u = int(name)
        out, inc = roster[name]
        for b in bytes.fromhex(word):
            k = b & 7
            if k < 3:
                if out[k] is None:
                    loss[u] += 1
                else:
                    sent[u, out[k], b >> 3] += 1
            else:
                assert 3 <= k < 6
                got[inc[k - 3], u, b >> 3] += 1
    assert sent == got
    return sent, loss


def named_book(raw, group):
    """Index named peers on the common 24-station science mounting."""
    ix = {u: k for k, u in enumerate(group["sites"])}
    result = {}
    for name, word in raw.items():
        out, inc = group["roster"][name]
        result[ix[int(name)]] = []
        for value in bytes.fromhex(word):
            door = value & 7
            peer = out[door] if door < 3 else inc[door - 3]
            result[ix[int(name)]].append((door < 3, ix[peer], value >> 3))
    return result


def measured():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "books.json.gz")[0]["rows"]
    record = {}
    witnesses = {}
    other_mounting = {}
    for level, group in data.items():
        roster = group["roster"]
        for i, entry in group["rows"].items():
            o, x, y = (entry[k] for k in ("o", "x", "y"))
            a = group["sites"][int(i)]
            seen = {}
            for k, proof in entry["survey"].items():
                u = int(k)
                sent, lost = payments(proof, roster)
                assert all(src == u for src, dst, mask in sent)
                w = [z & 7 for z in bytes.fromhex(proof[k])]
                assert len(w) == 3 and w == [(w[0] + j) % 3 for j in range(3)]
                seen[u] = {dst for src, dst, mask in sent}
                assert (
                    seen[u] == set(roster[k][0]) - {None}
                    and lost[u] + len(seen[u]) == 3
                )
            assert seen[o] == {a, x, y}
            mid_x = (set().union(*(seen[u] for u in seen[x] - {o})) | {x}) - {o}
            mid_y = (set().union(*(seen[u] for u in seen[y] - {o})) | {y}) - {o}
            cycle = entry["cycle"]
            if cycle:
                assert (
                    len(set(cycle)) == len(cycle) == 6
                    and cycle[:2] == [o, x]
                    and cycle[-1] == y
                )
                assert mid_x & mid_y == {cycle[3]}
                for j, v in enumerate(cycle):
                    assert seen[v] & set(cycle) == {cycle[j - 1], cycle[(j + 1) % 6]}
            else:
                assert (level, i) == ("1", "4") and mid_x.isdisjoint(mid_y)
            assert set(entry["cases"]) == {
                f"{s}/{e}/{n}" for s in (0, 1) for e in (0, 1) for n in (0, 1)
            }
            for label, trial in entry["cases"].items():
                second, early, on = map(int, label.split("/"))
                if cycle and on:
                    blank = entry["cases"][f"{second}/{early}/0"]
                    assert blank["fills"] != trial["fills"]
                    assert [c for c, _ in blank["costs"]] != [
                        c for c, _ in trial["costs"]
                    ]
                    assert blank["calibrations"] != trial["calibrations"]
                if level == "202":
                    old = original[
                        f"{i}/{'second' if second else 'first'}/{'early' if early else 'late'}/{on}"
                    ]
                    assert [old[k] for k in ("previous", "prep", "flight")] == [
                        trial[k] for k in ("prior", "prep", "science")
                    ]
                for phase in ("prior", "prep", "science"):
                    book = named_book(trial[phase], group)
                    assert other_mounting.setdefault((i, label, phase), book) == book
                science, loss = payments(trial["science"], roster)
                assert not loss
                if on:
                    assert (o, y if early else x, 0) in science
                else:
                    assert not science
                src_word = bytes.fromhex(trial["science"].get(str(o), ""))
                if on:
                    assert (
                        len(src_word) == 2
                        and src_word[0] >= 3
                        and roster[str(o)][1][src_word[0] - 3] == a
                    )
                    assert roster[str(o)][0][src_word[1]] == (y if early else x)
                else:
                    assert not src_word and not loss
                if not cycle:
                    assert not trial["calibrations"]
                    continue
                assert len(trial["costs"]) == len(trial["calibrations"]) == 6
                # One resident permits a payment with one more unit; a vacancy
                # needs two. The first probe issue is the actual ready door.
                initial = {}
                for v, (cost, raw) in zip(cycle, trial["costs"], strict=True):
                    receipts, loss = payments(raw, roster)
                    assert (
                        cost in (1, 2)
                        and sum(receipts.values()) + sum(loss.values()) == 1
                    )
                    assert (v in trial["fills"]) == (cost == 2)
                    [door] = bytes.fromhex(raw[str(v)])
                    assert (door & 7) < 3
                    initial[v] = door & 7
                for j, (src, stages) in enumerate(
                    zip(cycle, trial["calibrations"], strict=True)
                ):
                    assert len(stages) == 2
                    hand = initial.copy()
                    for stage, raw in enumerate(stages):
                        paid, lost = payments(raw, roster)
                        assert all(u in cycle for u in lost) and all(
                            u in cycle for u, v, k in paid
                        )
                        hits = []
                        out = []
                        for v in cycle:
                            w = bytes.fromhex(raw[str(v)])
                            outs = [a & 7 for a in w if (a & 7) < 3]
                            assert outs == [(hand[v] + k) % 3 for k in range(len(outs))]
                            hand[v] = (hand[v] + len(outs)) % 3
                            n = len(outs)
                            assert n == (len(w) - n) + 40 * (v == src)
                            hits.append(len(w) - n)
                            out.append(n)
                        assert (
                            sum(n for (u, v, k), n in paid.items() if v not in cycle)
                            + sum(lost.values())
                            == 40
                        )
                        if stage == 0:
                            warm = hand.copy()
                            continue
                        assert warm == hand
                        expect = [(54, 21, 9, 6, 9, 21)[(k - j) % 6] for k in range(6)]
                        assert out == expect
                        # All three independent witnesses receive the same
                        # counts as they issue, as they get zero grants.
                        for pos in (2, 3, 4):
                            if j in (0, 1, 5):
                                assert hits[pos] == expect[pos]
                                key = level, i, pos, j
                                assert witnesses.setdefault(key, hits[pos]) == hits[pos]
                        record[level, i] = tuple(cycle)
    assert len(record) == 3
    return record, witnesses


def metric():
    n = 6
    row = [F(k, 120) for k in (54, 21, 9, 6, 9, 21)]
    squared = [2 * (row[0] - v) for v in row]
    _, s, t, u, *_ = squared
    assert (s, t, u) == (F(11, 20), F(3, 4), F(4, 5)) and s + t - u == F(1, 2)

    # Checking the three unit triples establishes these linear eigenspace
    # identities for arbitrary squared ranges, including the measured triple.
    def basis(s, t, u):
        low = (t + u - s) / 2
        high = (s + t - u) / 2
        alternating = (2 * s - 2 * t + u) / 2
        return [
            ([1] * 6, 0),
            ([2, 1, -1, -2, -1, 1], low),
            ([0, 1, 1, 0, -1, -1], low),
            ([2, -1, -1, 2, -1, -1], high),
            ([0, 1, -1, 0, 1, -1], high),
            ([1, -1, 1, -1, 1, -1], alternating),
        ]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))

    for triple in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (s, t, u)):
        a, b, c = map(F, triple)
        row = [0, a, b, c, b, a]
        gram = [
            [(sum(row) / n - row[(j - i) % n]) / 2 for j in range(n)] for i in range(n)
        ]
        modes = basis(a, b, c)
        for i, (v, ev) in enumerate(modes):
            assert dot(v, v) > 0 and all(dot(v, w) == 0 for w, _ in modes[:i])
            assert [dot(r, v) for r in gram] == [ev * z for z in v]
    first, second, last = [basis(s, t, u)[i][1] for i in (1, 3, 5)]
    assert (first, second, last) == (F(1, 2), F(1, 4), F(1, 5))
    # The 4th eigenvalue is 1/4. A common relative squared-distance error
    # eta perturbs the centered Gram norm by at most eta*sum(D row)/2.
    assert 2 * second / sum(squared) == F(5, 34)
    return squared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rings, witnesses = measured()
    for key, ring in rings.items():
        print(key, ring)
        for pos in (3, 4, 2):
            print(ring[pos], tuple(witnesses[key + (pos, j)] for j in (0, 1, 5)))
    print(
        "Squared work ruler",
        metric(),
        "; minimum common fractional correction to some squared distance: 5/34.",
    )
