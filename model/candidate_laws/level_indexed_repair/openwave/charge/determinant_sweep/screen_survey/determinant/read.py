"""Exhaust the named connectors and recover each recorded path from both local word streams."""

from collections import Counter, defaultdict
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path
import gzip, json

HERE = Path(__file__).resolve().parent
Survey = run_path(str(HERE.parent / "layout.py"))["Survey"]
CHOSEN = (0, 8, 11, 9, 32, 36, 22, 2, 3)


def orient(route, s):
    return tuple(route) if s == 1 else (route[0], *route[:0:-1])


def trajectory(arcs, lane):
    homes = [u for arc in arcs for u in arc] + [0]
    return [2 * h + (i % 2 ^ lane) for i, h in enumerate(homes)]


def doors(route, near):
    demands = defaultdict(list)
    for step, (u, v) in enumerate(pairwise(route)):
        demands[u].append((step, near[u].index(v)))
    fails = [
        b
        for chain in demands.values()
        for ((_, x), (b, y)) in pairwise(chain)
        if y != (x + 1) % 3
    ]
    return {u: seq[0][1] for u, seq in demands.items()}, min(fails, default=None)


def follow(row, d, lane, opening, control=None):
    tape = bytes.fromhex(row)
    assert tape and len(tape) % 2 == 0
    resident = set(opening)
    hands = opening.copy()
    if control == "turn":
        hands[lane] = (hands[lane] + 1) % 3
    elif isinstance(control, int):
        resident.remove(control)
    u = lane
    paid = [u]
    for pos, (out, receipt) in enumerate(zip(tape[::2], tape[1::2], strict=True)):
        assert u in resident and out >> 3 == 1 << lane and out % 8 == hands[u]
        v = d["near"][u][out % 8]
        hands[u] = (hands[u] + 1) % 3
        if v == d["sink"]:
            assert receipt == 255 and pos == len(tape) // 2 - 1
        else:
            assert (
                receipt >> 3 == 1 << lane
                and 3 <= receipt % 8 < 6
                and d["priority"][v][receipt % 8 - 3] == u
            )
        paid.append(v)
        u = v
    assert u not in resident
    return paid


def short_odd(d):
    result = []

    def visit(path):
        for v in d["near"][2 * path[-1]]:
            h = v // 2
            if v == d["sink"] or h == d["drain"]:
                continue
            if h == 0 and len(path) > 2 and len(path) % 2:
                result.append(tuple(path))
            elif h not in path and len(path) < 9:
                visit([*path, h])

    visit([0])
    assert len(set(result)) == len(result)
    return result


def audit(d, level):
    s = Survey(level, d["drain"])
    old = json.load(gzip.open(HERE.parent / f"based{level}.json.gz"))
    assert old["drain"] == d["drain"]
    for name, (near, priority) in old["charts"].items():
        i = int(name)
        assert near == d["near"][i] and [v for v in priority if v >= 0] == [
            v for v in d["priority"][i] if v >= 0
        ]
    R = [r for _, r in s.based() if r]
    assert len(R[0]) == 5
    options = short_odd(d)
    assert Counter(map(len, options)) == {5: 2, 9: 14 if level == 1 else 10}
    tested = set()
    inter = Counter()
    recovered = set()
    controls = {}

    def check(name, path, section):
        key = f"{section}:{name}"
        if key in tested:
            return
        tested.add(key)
        op, fail = doors(path, d["near"])
        actual = follow(d[section][name], d, path[0], op)
        if fail is None:
            assert actual[: len(path)] == path
        else:
            assert (
                actual[: fail + 1] == path[: fail + 1]
                and actual[fail + 1] != path[fail + 1]
            )
        if name in d["controls"]:
            row = d["controls"][name]
            shifted = follow(row["turn"], d, path[0], op, "turn")
            assert shifted[1] != path[1]
            cut = row["block_at"]
            assert path[cut] not in path[:cut]
            stopped = follow(row["blocked"], d, path[0], op, path[cut])
            assert stopped == path[: cut + 1]
            controls[name] = (len(path) - 1, cut, fail, actual)

    for sh, lane in product((1, -1), (0, 1)):
        H = orient(R[0], sh)
        check(f"HH/{sh}/{lane}", trajectory((H, H), lane), "standards")
    for n, route in enumerate(R):
        if len(route) % 2:
            continue
        for st, lane in product((1, -1), (0, 1)):
            T = orient(route, st)
            direct = trajectory((T,), lane)
            do, fail = doors(direct, d["near"])
            assert fail is None
            check(f"T/{n}/{st}/{lane}", direct, "standards")
            for sh in (1, -1):
                H = orient(R[0], sh)
                path = trajectory((H, T, H), lane)
                _, f = doors(path, d["near"])
                assert f is not None
                inter[f >= len(H) + len(T)] += 1
                if f >= len(H) + len(T):
                    assert f == len(H) + len(T)
                check(f"HH/{n}/{sh}/{st}/{lane}", path, "science")
                for K in options:
                    triple = trajectory((H, T, K), lane)
                    ref = trajectory((H, K), lane)
                    both, failed = doors(triple, d["near"])
                    if failed is not None:
                        continue
                    # Check the short reference rather than assuming that
                    # the connector in one longer path realizes the quotient.
                    ro, ref_failed = doors(ref, d["near"])
                    assert ref_failed is None
                    assert level == 1 and K == CHOSEN and sh == 1 and st == -1
                    for a, b in ((ro, both), (do, both), (ro, do)):
                        assert any(a[u] != b[u] for u in a.keys() & b.keys())
                    check(f"HK/{lane}", ref, "standards")
                    check(f"HK/{n}/{sh}/{st}/{lane}", triple, "science")
                    recovered.add((n, sh, st, lane))
    assert {f"{k}:{w}" for k in ("science", "standards") for w in d[k]} == tested
    assert set(d["controls"]) == set(controls)
    assert (inter[True], inter[False]) == ((104, 112) if level == 1 else (436, 436))
    groups = {n for n, sh, st, lane in recovered}
    assert len(groups) == (21 if level == 1 else 0) and len(recovered) == 2 * len(
        groups
    )
    maximum = 24 if level == 1 else 81
    length, _, failed, real = controls[f"HH/{maximum}/1/1/0"]
    assert (
        real[failed] == 1
        and real[failed + 1] == 6
        and failed == (59 if level == 1 else 273)
    )
    example = None
    if level == 1:
        L, cut, failed, real = controls["HK/2/1/-1/0"]
        assert (L, cut, failed) == (26, 19, None) and real.index(0, 1) == 26
        assert real[5] == real[17] == 1
        T = orient(R[2], -1)
        H = orient(R[0], 1)
        short = trajectory((H, CHOSEN), 0)
        direct = trajectory((T,), 0)
        lengths = []
        for name, want in (("HK/0", short), ("T/2/-1/0", direct)):
            setting, f = doors(want, d["near"])
            assert f is None
            seen = follow(d["standards"][name], d, 0, setting)
            lengths.append(seen.index(0, 1))
        example = (*lengths, L, cut)
    return dict(
        total=sum(inter.values()),
        both=inter[True],
        success=len(recovered),
        tours=len(groups),
        options=len(options),
        long=length - 5,
        example=example,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with gzip.open(HERE / "books.json.gz") as f:
        measured = json.load(f)
    results = {level: audit(measured[str(level)], level) for level in (1, 2)}
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "odd-connector-return" and deck["rows"] == ["OW-01"]
    cells = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    a, b = results.values()
    assert cells[0] == [f"0 / {a['total']}", f"0 / {b['total']}", str(b["long"])]
    short, direct, full, cut = a["example"]
    assert cells[1] == [
        f"{short} / {direct} / {full}",
        str(a["tours"]),
        str(a["success"]),
    ]
    assert cells[2] == [str(cut), str(full), str(b["success"])]
    for level, panel in results.items():
        print(level, panel)
