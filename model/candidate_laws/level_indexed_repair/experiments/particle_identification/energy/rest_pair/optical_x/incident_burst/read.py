"""Read source incidences, individual backward and lateral work, and the retained target."""

import argparse
from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[3] / "photon/charged_target/converted_pair/rest_probe"
OLD = run_path(str(PHOTON / "read.py"))
load, peers, inbound = (OLD[k] for k in ("load", "peers", "inbound"))
X, R, L, D, P = 32676889, 32676866, 32676876, 32676894, 32676871
RIM = 32670725
GATE = {
    "off": [],
    "one": [R],
    "two": [R, R, R, R],
    "separate": [R, R, R, R],
    "substitute": [R],
}


def wire(z):
    if z is None:
        return None
    u, v, op, got, debit, credit = z
    assert peers(u)[op] == v and inbound(v)[got - 3] == u and 0 <= op < 3 <= got < 6
    assert debit > 0 and credit > 0
    return u, v


def panel(table):
    result = {}
    for name, (nocharge, rescue) in table.items():
        u = int(name)
        assert nocharge[-1] is None and all(t is not None for t in nocharge[:-1])
        assert (
            len(rescue) in (1, 2)
            and rescue[-1] is not None
            and all(t is None for t in rescue[:-1])
        )
        wins = nocharge[:-1] + [rescue[-1]]
        assert all(wire(v)[0] == u for v in wins)
        for i, t in enumerate(wins):
            assert t[2] == (wins[0][2] + i) % 3 and t[4] == wins[0][4] + i
        result[u] = (len(nocharge) - 1 + 2 - len(rescue), wins[0][2])
    return result


def read():
    z = load(HERE / "books.json.gz")
    original = load(
        HERE.parents[4]
        / "source_cone_geometry/free_release/recoil_target/optical_return/books.json.gz"
    )
    for k, (out, ins) in z["charts"].items():
        assert list(peers(int(k))) == out and list(inbound(int(k))) == ins
    assert len(z["rows"]) == 30
    for sense in (-1, 1):
        for src in ("optical", "direct", "vacant"):
            occupied = src != "vacant"
            base = original[f"{sense}/{R}/{src}"]
            rows = {mode: z["rows"][f"{sense}/{src}/{mode}"] for mode in GATE}
            for mode, row in rows.items():
                starts = row["start"]
                past = {int(u): list(bytes.fromhex(v)) for u, v in starts.items()}
                assert all(starts[u] == v for u, v in base["past"].items())
                credited = Counter({u: sum(i >= 3 for i in w) for u, w in past.items()})
                issued = Counter({u: sum(i < 3 for i in w) for u, w in past.items()})
                views = list(map(panel, row["stages"]))
                initial = {u: [n, h] for u, (n, h) in views[0].items()}
                assert initial[X] == [int(occupied), peers(X).index(R)]
                assert initial[R] == [1, peers(R).index(X)]
                if mode == "off":
                    expected = [None]
                else:
                    seq = [(R, X)]
                    if mode == "separate":
                        seq.append((X, R) if occupied else None)
                    if mode in ("two", "separate"):
                        seq.extend([(R, P), (R, RIM), (R, X)])
                    payouts = (
                        int(occupied) + int(mode in ("two", "substitute"))
                        if mode != "separate"
                        else 1
                    )
                    target = (
                        [L if occupied else R]
                        if mode == "separate"
                        else [R, L][:payouts]
                    )
                    expected = seq + [(X, v) for v in target] + [None]
                assert list(map(wire, row["steps"])) == expected
                funds = {
                    "off": [],
                    "one": [[0, [R]]],
                    "two": [[0, [R] * 4]],
                    "separate": [[0, [R]], [2, [R] * 3]],
                    "substitute": [[0, [R]], [1, [P, RIM, X]]],
                }[mode]
                assert row["funds"] == funds
                # Reconstruct the local stocks/doors and payment ordinals independently,
                # verifying every physical work bid on each disposable cut.
                stamps = [0]
                first = {"off": 0, "one": 1, "two": 4, "separate": 1, "substitute": 1}[
                    mode
                ]
                stamps.append(first)
                if mode == "separate":
                    stamps.append(5)
                at = 5 if mode == "separate" else first
                stamps.extend(range(at + 1, len(expected) + 1))
                assert len(views) == len(stamps)
                n = {u: v[0] for u, v in initial.items()}
                h = {u: v[1] for u, v in initial.items()}
                for j in range(len(expected) + 1):
                    # The initial panel precedes all later grants. In the substitute
                    # the second matched funding comes after the first source issue.
                    for at, grants in funds:
                        if at == j and j:
                            n.update(
                                {
                                    u: n[u] + multip
                                    for u, multip in Counter(grants).items()
                                }
                            )
                    for k, t in enumerate(stamps):
                        if t == j:
                            assert views[k] == {u: (n[u], h[u]) for u in initial}
                    for at, grants in funds:
                        if at == j == 0:
                            n.update(
                                {
                                    u: n[u] + multip
                                    for u, multip in Counter(grants).items()
                                }
                            )
                    if j == len(expected):
                        break
                    e = row["steps"][j]
                    if e is None:
                        assert n[X] < 2
                        continue
                    u, v, op, got, debit, credit = e
                    assert n[u] >= 2 and h[u] == op
                    n[u] -= 1
                    n[v] += 1
                    h[u] = (h[u] + 1) % 3
                    issued[u] += 1
                    credited[v] += 1
                    assert (debit, credit) == (issued[u], credited[v])
                    past[u].append(op)
                    past[v].append(got)
                assert {str(u): bytes(v).hex() for u, v in past.items()} == row[
                    "terminal"
                ]
                nreturn = sum(wire(t) == (X, R) for t in row["steps"])
                side = sum(wire(t) == (X, L) for t in row["steps"])
                if mode in ("one", "two"):
                    nr = 1 if mode == "one" else 2
                    assert views[1][X][0] == int(occupied) + nr
                    assert sum(wire(t) == (R, X) for t in row["steps"]) == nr
                    assert nreturn == int(occupied or nr == 2)
                    assert side == int(occupied and nr == 2)
                    # Exactly one R-owned job becomes available on each
                    # successful backward receipt, always on the same outlet.
                    assert n[R] - 1 == nreturn and peers(R)[h[R]] == P
                more = row["release"]
                if more:
                    assert wire(more) == (X, peers(X)[h[X]]) and n[X] >= 1
                else:
                    assert n[X] == 0
                for width, free in z["free"].items():
                    assert width in ("3", "4")
                    if mode in ("two", "separate", "substitute"):
                        assert (
                            free[f"{sense}/{src}/{mode}"] == free[f"{sense}/{src}/two"]
                        )
                        assert rows["two"]["release"][:4] == more[:4]
    print(
        "30 matched preparations, single/double incident work, all three named outlets, paid retained-target and free-continuation controls verified."
    )
    print(
        "At two incidences a vacant target also returns one full job. Only the occupied target sends the second job to L."
    )

    return z["rows"]


def replay(rows):
    def frame(label, mode, kind, meaning):
        row = rows[f"1/{kind}/{mode}"]
        return dict(
            label=label,
            observer="X, R and L on the positive-circulation preparation",
            clock="X counts its admissions. R and L sign the actual payments.",
            reading=meaning,
            values=[
                dict(label=name, value=str(sum(wire(z) == link for z in row["steps"])))
                for name, link in (
                    ("R inputs at X", (R, X)),
                    ("Returns at R", (X, R)),
                    ("Side payments at L", (X, L)),
                )
            ],
            evidence="README.md",
        )

    return dict(
        id="optical-x-two-incidences",
        rows=["OW-02"],
        title="Can one backward work payment weigh the optical catch?",
        preparation="The 1940 optical catch at X followed by one or two payments through the same physical link.",
        scope="Measured deposited work and side-exit control. The incident energies per projectile remain uncalibrated.",
        frames=[
            frame(
                "One input on occupied X",
                "one",
                "optical",
                "The returning deposit buys R's next job.",
            ),
            frame(
                "Two inputs on occupied X",
                "two",
                "optical",
                "X can now pay twice. One payment returns and the other reaches L.",
            ),
            frame(
                "Two inputs on vacant X",
                "two",
                "vacant",
                "R still gets the backward payment; L receives nothing.",
            ),
            frame(
                "Replace the second incidence",
                "substitute",
                "optical",
                "The local replacement reproduces the return, side payment and later free work.",
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = replay(read())
    dest = HERE / "replay.json"
    if args.record and not dest.exists():
        with dest.open("x") as f:
            f.write(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(dest.read_text()) == result
