"""What can 110 predict one receipt ahead? Exhaust the specified finite menu."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
D, R, S = F["D"], F["R"], F["S"]
BUYERS = F["TRIALS"]["C"]["BUYERS"]
TABLE = {
    63: [(119, 137, 33), (120, 137, 33), (122, 137, 34)],
    64: [
        (122, 136, 34),
        (122, 138, 33),
        (122, 138, 34),
        (123, 138, 33),
        (123, 138, 34),
        (125, 138, 33),
    ],
    66: [
        (119, 137, 34),
        (120, 137, 34),
        (123, 137, 34),
        (122, 136, 33),
        (123, 136, 33),
        (120, 136, 34),
    ],
}
RULE = {x: y for y, rows in TABLE.items() for x in rows}
assert len(RULE) == 15


def read(name, digest):
    return F["archive"](HERE, name, digest)


def records():
    base = (R["LOOPS"] / "source.json.gz").read_bytes()
    assert (
        sha256(base).hexdigest()
        == "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"
    )
    source = json.loads(decompress(base))
    trials = read(
        "third", "d49c281f247fe609e9353ac591e87746316ea340e3ffd83d2d242e3c8da887bf"
    )
    for prefix, od, wd in (
        (
            "",
            "c67e7dba7dc74d32df63c0830a65092274b88d5249842d23cf757eafd62fff69",
            "12e401651fa05e4c47df99cf590f7dc23264049e6189f8e31e30fe0de584133a",
        ),
        (
            "more-",
            "9cc39275405767fc1cb806c4524f6228292f8767e25cd9d1d08fbbf1652751b9",
            "90f4d653f9752ff11f06193598be8d58bd5776b1a5e0830f74f3623120a0569f",
        ),
    ):
        inside = read(prefix + "withheld", wd)
        for k, entry in read(prefix + "outside", od).items():
            if k.startswith("plain/"):
                trials[k] = dict(
                    entry,
                    words=entry["words"] | inside[k]["words"],
                    loss=inside[k]["loss"],
                )
    probes = read(
        "probes", "c39a8afe45cb28b171b1f273024230d8426e624e508225f13e0a6018df3f6d03"
    )
    extra = read(
        "two", "8dd8e77905321559a1beec3a44c41551df493a7d1ebe2a2b7c05916f564d59b9"
    )
    assert (
        trials.keys()
        == probes.keys()
        == extra.keys()
        == {f"plain/{arm}/{u}-{v}" for arm in "ABC" for u, v in combinations(BUYERS, 2)}
    )
    for k, entry in trials.items():
        outside = {u: t for u, t in entry["words"].items() if int(u) not in F["H"]}
        _, row = F["disclosed"](k, dict(entry, words=outside), source)
        ports = {int(u): v for u, v in row["roster"].items()}
        grants = dict.fromkeys(BUYERS, 7)
        grants[46] -= 1
        grants[14] += 1
        for h in k.split("/")[2].split("-"):
            grants[int(h)] += 1
        tape = S["settle"](
            ports,
            row["sink"],
            dict(entry, opening={u: row["start"][u][2:] for u in entry["words"]}),
            grants,
        )
        words = {v: S["answer"](v, t, ports) for v, t in tape.items()}
        yield k, words, row, probes[k] | extra[k]


def observe(w, row, measured):
    pred = R["H"]["graph"](w, row["sink"])
    past = set()
    counts = Counter()
    prefixes = []
    for j, (inc, _) in enumerate(w[110]):
        if not inc:
            continue
        todo = [(110, j)]
        while todo:
            e = todo.pop()
            if e in past:
                continue
            past.add(e)
            u, i = e
            if w[u][i][0]:
                counts[u] += 1
            todo.extend(pred[e])
        # A value absent here means no new receipt of that reader was delivered.
        report = {u: n + row["start"][str(u)][0] for u, n in counts.items()}
        for sender, marks in measured.items():
            start = row["start"][sender][0]
            assert max(0, marks[len(prefixes)] - start) == counts[int(sender)]
        prefixes.append(report)
        if len(prefixes) == 8:
            break
    assert row["start"]["110"][0] == 11 and len(prefixes) == 8
    assert all(str(u) in measured for u in (3, 5, 19, 29, 57, 75, 137))
    # Check the return itself, independently of the five-book decoder.
    residents = {int(u): a[0] for u, a in row["start"].items() if a[2] == 1}
    edges, _, _ = D["boundary"](w, residents, {}, True)
    distance = {(110, 18): 0}
    todo = [(110, 18)]
    for x in todo:
        for y in edges.get(x, ()):
            if y not in distance:
                todo.append(y)
            assert distance.setdefault(y, distance[x] + 1) == distance[x] + 1
    return prefixes, distance[110, 19]


def limit(samples):
    """Test every fixed pair, and every adaptive two-query decision tree."""
    seq = list(samples.values())
    queries = {(v, j) for ms in seq for j, m in enumerate(ms[:7]) for v in m}
    values = {q: tuple(ms[q[1]].get(q[0]) for ms in seq) for q in queries}
    values = {q: r for q, r in values.items() if len(set(r)) > 1}
    for binary in (False, True):
        y = [ms[7][75] == 66 if binary else ms[7][75] for ms in seq]
        # Each bit identifies two cases requiring distinct predictions.
        pairs = [(a, b) for a, b in combinations(range(len(seq)), 2) if y[a] != y[b]]
        residual = {}
        for q, col in values.items():
            groups = {}
            for i, (a, b) in enumerate(pairs):
                v = col[a]
                if v == col[b]:
                    groups[v] = groups.get(v, 0) | (1 << i)
            residual[q] = groups
        masks = {q: sum(g.values()) for q, g in residual.items()}
        assert all(masks.values()) and all(
            a & b for a, b in combinations(masks.values(), 2)
        )
        # For every ambiguous first answer, a second column must separate
        # all still-conflicting pairs in that answer class.
        possible = {
            q
            for q, g in residual.items()
            if all(
                any(not (m & conflict) for m in masks.values())
                for conflict in g.values()
            )
        }
        assert len(possible) == (9 if binary else 0)
        assert all(j == 6 for u, j in possible)
        if binary:
            assert not any(
                all(
                    any(v % 2 and not (m & conflict) for (v, j), m in masks.items())
                    for conflict in g.values()
                )
                for (u, i), g in residual.items()
                if u % 2
            )
    for ms in seq:
        m = ms[6]
        assert m[0] in {182, 183, 185, 186, 187}
        yes = (
            m[0] == 183
            or (m[0] == 182 and m[137] == 34)
            or (m[0] == 185 and m[211] == 6)
        )
        assert yes == (ms[7][75] == 66)


def first_tests():
    samples = {}
    direct = {}
    lengths = Counter()
    short = Counter()
    misses = []
    for k, w, row, measured in records():
        ms, n = observe(w, row, measured)
        samples[k] = ms
        direct[k] = measured
        y = ms[7][75]
        m = ms[6]
        lengths[n, y] += 1
        if "/C/" not in k:
            word = tuple(r[75] for r in ms[:7])
            assert word == (42, 42, 42, 48 if "29" in k else 45, 49, 49, 60)
            short[word[3], n] += 1
        for v, b, c in ((19, 34, 37), (57, 16, 17)):
            yes = (m[5], m[v], m[137]) in {
                (197, b, 34),
                (197, c, 33),
                (198, b, 34),
                (198, c, 34),
            }
            if yes != (y == 66):
                misses.append((k, v))
        assert RULE[m[3], m[29], m[137]] == y
    assert lengths == {(8, 63): 4, (8, 64): 155, (10, 66): 39}
    assert short == {(45, 8): 100, (45, 10): 10, (48, 8): 3, (48, 10): 19}
    assert misses == [("plain/C/0-29", 19), ("plain/C/0-29", 57)]
    for v in (19, 57):

        def selected(ms):
            return tuple(ms[6][i] for i in (5, v, 137))

        assert {selected(x) for k, x in samples.items() if "/C/" in k} <= {
            selected(x) for k, x in samples.items() if "/C/" not in k
        }
    for case, y in (("B/0-29", 63), ("B/0-50", 64), ("C/0-29", 66)):
        ms = samples["plain/" + case]
        assert [ms[6][v] for v in (5, 19, 57, 137)] == [197, 37, 17, 34] and ms[7][
            75
        ] == y
    assert samples["plain/A/29-50"][:6] == samples["plain/A/14-29"][:6]
    assert {samples[k][7][75] for k in ("plain/A/29-50", "plain/A/14-29")} == {63, 66}
    limit(samples)
    print("198 doubles, path and native target", lengths)
    return direct


def stress(size, digest):
    data = read("stress" if size == 3 else "four", digest)
    assert (
        data["marks"].keys()
        == data["digests"].keys()
        == {
            a + "/" + "-".join(map(str, c))
            for a in "ABC"
            for c in combinations(BUYERS, size)
        }
    )
    return data["marks"]


def predict(bit, b, c):
    if c not in (33, 34):
        return None
    if b == 138:
        return 64
    if b == 137:
        return 63 if bit or c == 33 else 66
    if b == 136:
        return 64 if bit and c == 34 else 66
    return None


def final_check(direct):
    more = stress(3, "6bb499e1e1188e07bb9b124e8c55cfe2670bcf1a1c5c9b60aea8580bccfd2842")
    errors = set()
    absent = set()
    for k, r in more.items():
        t = tuple(r[str(v)][6] for v in (3, 29, 137))
        if t not in RULE:
            absent.add(k)
        elif RULE[t] != r["75"][7]:
            errors.add(k)
    assert errors == {arm + "/0-25-29" for arm in "ABC"}
    assert absent == {arm + "/" + s for arm in "ABC" for s in ("0-25-50", "0-29-50")}
    for k, r in (direct | more).items():
        assert predict(r["3"][4] == 113, r["29"][6], r["137"][6]) == r["75"][7]
    print("660 triples. 651 exact, 3 misses, 6 unseen inputs.")

    fresh = stress(
        4, "f48d80b5ad96419ee4bbc27d7bc22683f3887604f99eb60984576e93a4fe702a"
    )
    counts = Counter()
    for arm, earlier, y in (("A", 111, 66), ("B", 113, 63)):
        sample = fresh[arm + "/0-12-14-29"]
        assert (sample["3"][4], sample["29"][6], sample["137"][6], sample["75"][7]) == (
            earlier,
            137,
            34,
            y,
        )
    discarded = Counter()
    pairs = {}
    for r in fresh.values():
        b, c = r["29"][6], r["137"][6]
        y = r["75"][7]
        assert predict(r["3"][4] == 113, b, c) == y
        counts[y] += 1
        pairs.setdefault((b, c), Counter())[y] += 1
        if predict(False, b, c) != y:
            discarded[y] += 1
    assert counts == {63: 171, 64: 878, 66: 436}
    assert discarded == {63: 36, 64: 36}
    assert pairs == {
        (136, 33): {66: 84},
        (136, 34): {64: 36, 66: 28},
        (137, 33): {63: 135},
        (137, 34): {63: 36, 66: 324},
        (138, 33): {64: 546},
        (138, 34): {64: 296},
    }
    assert len(fresh) - sum(max(row.values()) for row in pairs.values()) == 64
    print(
        "1485 four-buyer tests, exact. Forced zero misses 72. Pair alone misses at least 64."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    final_check(first_tests())
