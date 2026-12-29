"""Measure local work and record changes on consecutive native returns.
A fresh grant enters at J. Each price panel spends on a disposable copy.
Native holding and local task costs require separate calibration as projectile
energy, physical momentum or kinetic work on a freely recoiling target.
"""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = HERE.parents[2] / "photon/charged_target/converted_pair"
OPEN = run_path(str(OPT / "opened_x_read.py"))
ORIGIN = run_path(str(OPT / "catch_origin_read.py"))
peers, load, priced = OPEN["peers"], OPEN["load"], OPEN["PRICED"]
A, D, N = OPEN["X"], OPEN["D"], OPEN["N"]
J = OPEN["NX"][0]
B, C = 32670739, 32676879
SITES = J, A, B, C
LABEL = {A: "A", B: "B", C: "C"}


def panel(row):
    assert len(row["clocks"]) == len(SITES) and len(row["prices"]) == len(SITES)
    raw = {str(u): x for u, x in zip(SITES, row["prices"], strict=True)}
    st = priced(raw, SITES)
    clocks = {u: tuple(c) for u, c in zip(SITES, row["clocks"], strict=True)}
    # A successful free payment costs zero. Otherwise the payer obtained
    # exactly one or two grants before its next successful local task.
    cost = {u: 0 if raw[str(u)][0] else raw[str(u)][1] for u in SITES}
    assert cost == {u: max(2 - n, 0) for u, (n, _) in st.items()}
    return st, clocks, cost


def named_prices(state, site):
    """Other fixed-contact costs follow from the paid next task and cyclic order."""
    stock, k = state[site]
    return tuple(max(0, 2 - stock + (i - k) % 3) for i in range(3))


def read_trial(row, history, condition, b_stock, c_stock, first, launch):
    opening, previous, base = panel(row["before"])
    st, cl, expense = panel(row["admitted"])
    assert (
        cl
        == previous
        == {u: tuple(ORIGIN["local_counts"](history.get(str(u), ""))) for u in SITES}
    )
    assert [opening[u][0] for u in SITES] == [
        1,
        int(condition == "caught"),
        b_stock,
        c_stock,
    ]
    assert peers(J)[opening[J][1]] == first
    assert all(peers(u)[opening[u][1]] == J for u in (A, B))
    if first == C:
        assert peers(C)[opening[C][1]] == J
    assert st == opening | {J: (1 + launch, opening[J][1])}
    path = [J]
    snap = [(st, cl, expense)]
    words = defaultdict(bytearray)
    for step in row["steps"]:
        u, v, k, r, i, j = step["ticket"]
        assert u == path[-1] and v in SITES and [u, v, k, r] == OPEN["ticket"](u, v)
        further, clock, expense = panel(step["after"])
        assert further == OPEN["payment"](st, u, v)
        assert clock == {
            w: (c + int(w == v), n + int(w == u)) for w, (c, n) in cl.items()
        }
        assert (i, j) == (clock[u][1], clock[v][0])
        assert all(further[w][0] == n + int(w == v) for w, (n, _) in opening.items())
        words[u].append(k)
        words[v].append(r)
        path.append(v)
        snap.append((further, clock, expense))
        st, cl = further, clock
    assert panel(row["clear"]) == snap[-1]
    assert {str(u): w.hex() for u, w in words.items()} == row["suffix"]
    expect = [J]
    if launch:
        door = peers(J).index(first)
        for j in range(3):
            v = peers(J)[(door + j) % 3]
            expect.append(v)
            if opening[v][0] == 0:
                break
            expect.append(J)
        assert opening[expect[-1]][0] == 0 and st[expect[-1]][0] == 1
    assert path == expect
    return path, snap, {u: base[u] - expense[u] for u in SITES}


def comparisons(results, rows):
    gains = run_path(str(OPT / "inlet_sources_read.py"))["wirings"]()
    for sense in (-1, 1):
        for h in gains:
            assert h[A] == 3 and h[J] == 8

            def at_a(panel):
                n, k = panel[A]
                return h[A] * n + sum(h[A] - h[v] for v in peers(A)[:k])

            for cond in ("caught", "diverted", "dark"):
                for b in (0, 1):
                    for first in (A, B):
                        path, series, _ = results[sense, cond, b, 0, first, 1]
                        baseline = at_a(series[0][0])
                        readings = [at_a(st) - baseline for st, _, _ in series]
                        if first == B:
                            assert all(v == 0 for v in readings)
                        elif cond == "caught":
                            assert readings[:3] == [0, 3, -5] and all(
                                v == -5 for v in readings[2:]
                            )
                        else:
                            assert readings == [0, 3]
        for control in ("diverted", "dark"):
            for first in (A, B):
                contrast = {}
                for u in SITES:
                    savings = {}
                    for hit in (0, 1):
                        for other in (0, 1):
                            k = (sense, "caught" if hit else control, other, 0, first)
                            assert results[k + (0,)][2] == dict.fromkeys(SITES, 0)
                            savings[hit, other] = results[k + (1,)][2][u]
                    contrast[u] = (
                        savings[1, 1] - savings[1, 0] - savings[0, 1] + savings[0, 0]
                    )
                assert contrast == {J: 0, A: 0, B: -int(first == A), C: int(first == A)}
        straight = results[sense, "caught", 1, 0, B, 1][1]
        twice = results[sense, "caught", 1, 0, A, 1][1]
        assert len(twice) == 6 and len(straight) == 4
        full_rows = [rows[f"{sense}/caught/1/0/{s}/1"] for s in ("A", "B")]
        panels = [[r["admitted"]] + [e["after"] for e in r["steps"]] for r in full_rows]
        # B's optical prehistory is empty (checked separately against the
        # full archived flight). The A excursion produces no B word. Thus
        # the entire B notebook, including absolute dates, agrees through
        # receipt, return and settlement on both preparations.
        assert all(r["before"]["clocks"][2] == [0, 0] for r in full_rows)
        assert all(B not in step["ticket"][:2] for step in full_rows[0]["steps"][:2])
        expected_b = bytes([OPEN["SLOT"](J, B), peers(B).index(J)]).hex()
        assert all(r["suffix"][str(B)] == expected_b for r in full_rows)
        assert all(r["clear"]["clocks"][2] == [1, 1] for r in full_rows)
        assert all(p["clocks"][2] == [0, 0] for p in panels[0][:3])
        for earlier, later in zip(panels[0][2:], panels[1], strict=True):
            # B receives and pays at the same dates; J remembers an earlier
            # exchange with A. Every directional work ticket at J and B agrees.
            for idx, u in enumerate(SITES):
                if u != A:
                    assert earlier["prices"][idx] == later["prices"][idx]
                d = tuple(
                    a - b for a, b in zip(earlier["clocks"][idx], later["clocks"][idx])
                )
                assert d == ((1, 1) if u in (J, A) else (0, 0))
        for start, theta in ((0, A), (2, B)):
            before, _, _ = twice[start]
            after, _, _ = twice[start + 2]
            # The work is back at J. The mirror's paid door has advanced,
            # while the work available to spend at either station is restored.
            assert [s[0] for s in before.values()] == [s[0] for s in after.values()]
            assert {u for u in SITES if before[u] != after[u]} == {theta, J}
            assert tuple(
                b - a
                for a, b in zip(named_prices(before, theta), named_prices(after, theta))
            ) == tuple(2 if v == J else -1 for v in peers(theta))
        # Three real mirrors close the cycle. An opening door may be part of
        # a proposed energy function: the following contradiction still holds
        # even allowing arbitrary orientation dependence in that function.
        cycle = {}
        for b, c, s in ((1, 0, A), (1, 0, B), (0, 1, C)):
            r = rows[f"{sense}/caught/{b}/{c}/{LABEL[s]}/1"]
            first = r["admitted"]["prices"][0]
            post = r["steps"][1]["after"]["prices"][0]
            assert r["steps"][1]["ticket"][:2] == [s, J]
            cycle[s] = first, post
        for s, v in zip((A, B, C), (B, C, A), strict=True):
            assert cycle[s][1] == cycle[v][0]
        assert len({str(pair[0]) for pair in cycle.values()}) == 3
    return results


def verify(data):
    assert tuple(data["sites"]) == SITES and peers(J) == (B, C, A)
    assert data["clock_columns"] == ["receipts", "issues"]
    assert data["ticket_columns"] == [
        "payer",
        "payee",
        "sent_word",
        "received_word",
        "payer_issue",
        "payee_receipt",
    ]
    original = load(OPT / "paired_star.json.gz")["trials"]
    decode = OPEN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]
    results = {}
    for sense in (-1, 1):
        for condition in ("caught", "diverted", "dark"):
            standard = original[
                f"{sense}/" + ("blank" if condition == "dark" else "flight")
            ]
            raw = standard["prefixes"]["final" if condition == "dark" else "at_D"]
            if condition != "dark":
                raw += bytes(
                    OPEN["ticket"](D, A if condition == "caught" else N)[2:]
                ).hex()
            hist = {
                str(u): v
                for u, v in ORIGIN["bilateral"](decode(raw, standard["start"])).items()
            }
            assert data["preparations"][f"{sense}/{condition}"] == hist
            for b, c, first in [(b, 0, v) for b in (0, 1) for v in (A, B)] + [
                (0, c, C) for c in (0, 1)
            ]:
                for launch in (0, 1):
                    key = f"{sense}/{condition}/{b}/{c}/{LABEL[first]}/{launch}"
                    results[sense, condition, b, c, first, launch] = read_trial(
                        data["rows"][key], hist, condition, b, c, first, launch
                    )
    assert len(results) == len(data["rows"]) == 72
    return comparisons(results, data["rows"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "books.json.gz"))
    print(
        "72 preparations. A's return hands the same local J/B task panels to B as "
        "a direct launch. Both active reflectors move one extra task saving from B "
        "to C in the interaction contrast; it vanishes on the direct B route."
    )
    print(
        "Three actual mirror returns close a cycle of three paid J panels. No "
        "function of these panels alone strictly decreases on all three returns."
    )
