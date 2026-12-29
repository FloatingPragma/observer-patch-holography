"""Price a returning unit under separate signed calibrations.

The real-valued meter covers active B,D,X. Its held outlets' assigned
stock gains apply on reception with a fixed door. Unmeasured outlet turn
terms are not needed for the radius-one comparison at D.
"""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "inlet_sources_read.py"))
OPEN = BASE["OLD"]
REL = run_path(str(HERE / "catch_release_read.py"))
OLD = run_path(str(HERE / "catch_origin_read.py"))
B, D, X, N, L, R, T, U = (BASE[k] for k in ("B", "D", "X", "N", "L", "R", "T", "U"))
A, C, BACK = 32670739, 32670748, 32670725
RING = [X, L, A, C, BACK, R]
CORE = {B, D, X}
peers, load, priced = BASE["peers"], BASE["load"], BASE["priced"]


def read(panel, sites):
    prices = priced(panel["prices"], sites)
    assert set(map(int, panel["clocks"])) == sites
    return prices, {int(u): tuple(t) for u, t in panel["clocks"].items()}


def region(area, first, last, h):
    """Only moving doors inside the previously calibrated core may contribute."""
    result = 0
    for u in area:
        if first[u] == last[u]:
            continue
        a, k = first[u]
        b, j = last[u]
        result += h[u] * (b - a)
        if k != j:
            assert u in CORE

            def offset(r):
                return sum(h[u] - h[v] for v in peers(u)[:r])

            result += offset(j) - offset(k)
    return result


def ternary():
    book = run_path(str(HERE.parents[2] / "charge/read.py"))
    return book["calibrate"](load(book["HERE"] / "books.json.gz"))


def signed(path, panels, wires, meter):
    opening, admitted, *times = panels
    assert path[:9] == RING + [X, D, B]

    def changed(a, b):
        return {u for u in a if a[u] != b[u]}

    assert changed(admitted, times[5]) == set(RING)
    assert all(admitted[u][0] == times[5][u][0] for u in admitted)
    assert all(times[5][u][1] == (admitted[u][1] + 1) % 3 for u in RING)
    at_d = times[6]
    shell = {D, *peers(D)}
    assert shell == {D, X, B, N} and changed(opening, at_d) & shell == {D, X}
    assert set(RING) & shell == {X}
    for h in wires:
        x, d, left_gain, r = (h[u] for u in (X, D, L, R))
        assert x == 3 and d == 1 and left_gain + r == 3 * x - d == 8
        for step, u in ((1, L), (5, R), (6, X), (7, D), (8, B)):
            assert path[step] == u
            pre, post = ([admitted] + times)[step - 1 : step + 1]
            assert (
                post[u] == (pre[u][0] + 1, pre[u][1])
                and region({u}, pre, post, h) == h[u]
            )
        assert (
            max(abs(left_gain - x), abs(r - x)) >= abs(left_gain + r - 2 * x) / 2 == 1
        )
        assert region(CORE, admitted, times[5], h) == x - left_gain == -5
        assert region(CORE, opening, times[5], h) == 2 * x - left_gain == -2
        assert region({X, *peers(X)}, opening, admitted, h) == x
        assert region(shell, opening, at_d, h) == 2 * x - left_gain == -2
        assert (
            region({D}, opening, at_d, h) == d
            and region({X}, opening, at_d, h) == 2 * x - left_gain - d
        )
        flight = path[-1] == 32676879
        assert region(CORE, opening, times[-1], h) == 2 * x - left_gain + (
            0 if flight else h[B] - h[T]
        )
        assert region({X}, opening, times[-1], h) == 2 * x - left_gain - d == -3
    q, offsets = meter

    def inventory(u, position):
        n, k = position
        return (q.get(u, 0) * n + offsets.get(u, (0, 0, 0))[k]) % 3

    def residue(panel):
        diff = {
            u: (inventory(u, s) - inventory(u, opening[u])) % 3
            for u, s in panel.items()
        }
        return {u: v for u, v in diff.items() if v}

    assert [q.get(u, 0) for u in RING + [D]] == [0, 0, 0, 0, 0, 1, 2]
    assert residue(admitted) == {}
    assert residue(times[5]) == {R: 1, BACK: 2}
    assert residue(at_d) == {R: 1, BACK: 2, X: 1, D: 2}
    assert all(sum(residue(p).values()) % 3 == 0 for p in times)


def source_sense(history, faces, sense):
    """Read the launch near 1940 independently of the remote catch."""
    assert history[:2] == [1940, 2035]
    visit = history.index(2037)
    assert history[visit - 1] == (2038 if sense == 1 else 2042)
    counts = Counter(zip(history, history[1:]))
    circulation = tuple(
        sum(counts[u, v] - counts[v, u] for u, v in zip(face, face[1:] + face[:1]))
        for face in faces
    )
    assert circulation == ((2, -2) if sense == 1 else (-4, -1))


def verify(data):
    assert data["ring"] == RING and all(
        v in peers(u) for u, v in zip(RING, RING[1:] + RING[:1])
    )
    ref = load(HERE / "catch_release.json.gz")["rows"]
    star = load(HERE / "paired_star.json.gz")["trials"]
    cal = BASE["wirings"]()
    trits = ternary()
    sites = set(data["sites"])
    assert sites == {
        N,
        *set().union(*(set(REL["walk"](r["suffix"])) for r in ref.values())),
    }
    assert set(data["rows"]) == set(ref) and len(ref) == 12
    faces = load(HERE.parents[1] / "field_release/books.json.gz")["faces"]
    for case in ("flight", "last", "blank"):
        for destination in (X, N):
            assert data["rows"][f"-1/{case}/{destination}"] == data["rows"][
                f"1/{case}/{destination}"
            ]
    count = 0
    for key, row in data["rows"].items():
        prior = ref[key]
        sense, case, destination = key.split("/")
        old = star[f"{sense}/{case}"]
        raw = old["prefixes"]["at_D" if case != "blank" else "final"]
        if case != "blank":
            raw += bytes(OPEN["ticket"](D, int(destination))[2:]).hex()
        history = OPEN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"](raw, old["start"])
        if case == "flight":
            source_sense(history, faces, int(sense))
        words = OLD["bilateral"](history)
        assert row["past"] == {str(u): words.get(u, "") for u in sites}
        before, c0 = read(row["opening"], sites)
        admitted, c1 = read(row["admitted"], sites)
        assert (
            c0
            == c1
            == {u: tuple(OLD["local_counts"](row["past"][str(u)])) for u in sites}
        )
        assert {str(u): row["opening"]["prices"][str(u)] for u in (X, L)} == prior[
            "before"
        ]
        assert admitted == before | {X: (before[X][0] + 1, before[X][1])}
        p = REL["walk"](prior["suffix"])
        assert len(row["steps"]) == max(len(p) - 1, 0)
        paid, last = admitted, c1
        panels = [before, admitted]
        source = X
        for step, target in zip(row["steps"], p[1:], strict=True):
            assert step["ticket"] == OPEN["ticket"](source, target)
            further, cl = read(step["after"], sites)
            assert further == OPEN["payment"](paid, source, target)
            assert cl == {
                u: (c + int(u == target), i + int(u == source))
                for u, (c, i) in last.items()
            }
            assert all(
                further[u][0] == n + int(u == target) for u, (n, _) in before.items()
            )
            panels.append(further)
            paid, last, source = further, cl, target
            count += 1
        assert read(row["clear"], sites) == (paid, last)
        assert {str(u): row["clear"]["prices"][str(u)] for u in (X, L)} == prior[
            "clear"
        ]
        if p:
            assert p[0] == X and before[p[-1]][0] == 0 and paid[p[-1]][0] == 1
            signed(p, panels, cal, trits)
        else:
            assert paid == admitted and paid[X][0] == 1
    assert count == 46
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "moving_charge.json.gz"))
    print(
        "Four flights, 46 payments and eight silent controls. After six contacts work "
        "returns to X. The ternary survey leaves +1 at R, −1 at 32670725, zero at X."
    )
    print(
        "On the two restored active-core wirings, B,D,X together read −5 relative "
        "to the funded starting cut, −2 relative to before funding. When work next "
        "reaches D, its radius-one ball reads −2, versus +3 around X at release."
    )
