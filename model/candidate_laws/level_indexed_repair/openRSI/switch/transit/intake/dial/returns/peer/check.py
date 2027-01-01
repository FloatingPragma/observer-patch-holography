"""Compare the native registrations with independently reconstructed pasts."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHAIN = run_path(str(HERE.parent / "chain" / "check.py"))
P = CHAIN["RET"]
TEST = P["TEST"]
CASES = P["CASES"]
RAW = P["archive"](
    "peer/records.json.gz",
    "ee81361999183fdb5fe881ae2bce5d1b97550688433b4974c171811f8fd60a3c",
)
PAIRS = ((186, 5), (186, 27), (10, 131), (170, 131))


def history(panel, opening, reverse, registrations, extra=None):
    words, row = panel
    digest = sha256(
        json.dumps(words, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    roster = {int(u): v for u, v in row["roster"].items()}
    if reverse:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    full = {}
    assert set(map(int, opening)) <= words.keys()
    for u, w in words.items():
        prefix = P["READ"]["S"]["answer"](
            u, bytes.fromhex(opening.get(str(u), "")), roster
        )
        a, b = row["start"][str(u)][:2]
        assert len(prefix) == a + b and sum(inc for inc, _ in prefix) == a
        full[u] = prefix + w
    pred = TEST["R"]["H"]["graph"](full, row["sink"])

    def marks(u):
        reached = set()
        counts = Counter()
        out = []
        for i, (inc, _) in enumerate(full[u]):
            if not inc:
                continue
            visit = [(u, i)]
            while visit:
                e = visit.pop()
                if e in reached:
                    continue
                reached.add(e)
                visit.extend(pred[e])
                if full[e[0]][e[1]][0]:
                    counts[e[0]] += 1
            out.append(counts.copy())
        return out

    data = {u: marks(u) for pair in registrations for u in pair}
    for (u, v), (signed, x, y) in registrations.items():
        assert digest == signed
        assert x == [m[v] for m in data[u]]
        assert y == [m[u] for m in data[v]]
    if extra is not None:
        for u in extra:
            extra[u] = data[u] if u in data else marks(u)
    assert len(full[186]) == 29 and len(data[186]) == 15
    return full[186], data[186]


def trits(marks):
    s = 0
    out = []
    for m in marks:
        s = 2 - s if m % 3 == 0 else (s + 1) % 3
        out.append(s)
    return out


def equations(panel, registered=None):
    _, _, rc, edges = registered or TEST["register"](panel)
    basis = {}
    path, root = P["CLOSE"]["forest"](edges, basis)
    add = P["add"]

    def gap(i, j, u=186):
        a, b = rc[u, i], rc[u, j]
        assert root[a] == root[b] and a[1] < b[1]
        return add(path[b], path[a], -1)

    def check(form, n):
        assert not P["reduce_row"](add(form, P["R"], -n), basis), n

    return gap, check


def bounds(panel, key):
    gap, check = equations(panel)
    add, z, s = P["add"], P["Z"], P["S"]
    check(gap(7, 8), 1)
    check(gap(4, 5), 5)
    if key in ("A", "0", "B"):
        check(add(add(gap(35, 36, 56), gap(21, 22, 83)), z), 3)
    else:
        check(z, 0)
    last = add(gap(7, 15), z, -1)
    middle = gap(5, 13)
    if key == "B":
        check(add(gap(161, 162, 3), s), 1)
        check(add(add(gap(25, 26, 1), gap(32, 33, 2)), s, -1), 2)
        last, middle = add(last, s, -1), add(middle, s, -1)
    check(last, dict(zip(CASES, [115, 75, 81, 82, 110]))[key])
    check(middle, dict(zip(CASES, [70, 57, 58, 61, 67]))[key])


def verify(data):
    def series(u, i):
        return [data[key][i - 1][u] for key in CASES]

    odd = {u for rows in data.values() for m in rows for u in m if u % 2}
    counts = Counter(max(Counter(series(u, 15)).values()) for u in odd)
    assert counts == {3: 5, 4: 9, 5: 78}
    assert series(5, 15) == [260, 257, 260, 260, 259]
    assert series(131, 13) == [67, 65, 67, 67, 67]
    assert series(5, 8) == [226, 229, 228, 226, 226]
    assert series(5, 10) == [240, 246, 240, 244, 240]
    assert [(x + y) % 3 for x, y in zip(series(5, 8), series(5, 10))] == [1, 1, 0, 2, 1]
    decoder, taps = {}, {}
    for key in CASES:
        marks = [m[5] for m in data[key]]
        states = trits(marks)
        for i in range(3, 16):
            n = [0, 1, 6, 8, 20, 21, 32, 36] + P["TAIL"][key]
            date = n[i - 3] - 20
            m = marks[i - 1]
            entry = i, m, states[i - 1]
            if i >= 10:
                assert entry not in decoder
            assert decoder.setdefault(entry, date) == date
            residue = (marks[7] + marks[9]) % 3 if i >= 10 else 0
            assert taps.setdefault((i, m, residue), date) == date


def main():
    assert all(RAW["0"]["186-5"][k][1:] == RAW["1"]["186-5"][k][1:] for k in CASES)
    full, by_mode = set(), {"0": {}, "1": {}}
    for key, panel, opening, reverse in CHAIN["five"]():
        mode = str(int(reverse))
        if not reverse:
            assert opening == RAW["opening"]["B" if key == "B" else "A"]
        registrations = {(u, v): RAW[mode][f"{u}-{v}"][key] for u, v in PAIRS}
        word, marks = history(panel, opening, reverse, registrations)
        full.add(word)
        by_mode[mode][key] = marks
        bounds(panel, key)
        tape = CHAIN["count"](panel[0], panel[1]["sink"])[0]
        dates = CHAIN["closes"](*panel, tape)[0]
        assert [dates[186, i] - dates[186, 7] for i in range(3, 16)] == [
            2 * (n - 20) for n in [0, 1, 6, 8, 20, 21, 32, 36] + P["TAIL"][key]
        ]
        assert registrations[170, 131][2][53:58] == [
            40,
            40 if key in ("0", "B") else 43,
            43,
            43,
            46,
        ]
        if key in ("A", "14"):
            assert registrations[10, 131][2][53:57] == (
                [132] * 4 if key == "A" else [129, 129, 130, 132]
            )
    assert len(full) == 1
    for data in by_mode.values():
        verify(data)
    print("One registered peer, one trit. Five purchases, both priorities.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
