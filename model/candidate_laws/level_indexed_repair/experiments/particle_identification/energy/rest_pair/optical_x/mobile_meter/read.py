"""Read the remote calibration and the receiving groups' actual paid words."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "chart.py"))
X, P, Y, GUIDE, END, REMOTE, OUT, MAP = [
    G[k] for k in ("X", "P", "Y", "GUIDE", "END", "REMOTE", "OUT", "MAP")
]
FOUR = G["CHARGE"]["REF"]
GROUPS = [[MAP[v] for v in group] for group in G["CHARGE"]["GROUPS"]]
B = MAP[G["METER"]["B"]]
WEIGHTS = {v: g for group, g in zip(GROUPS, (3, 3, -3, -4), strict=True) for v in group}


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def ticket(t, chart, clock=None):
    u, v, send, receive, d, c = t
    assert send < 3 and 3 <= receive < 6
    assert chart[str(u)][0][send] == v and chart[str(v)][1][receive - 3] == u
    if clock is not None:
        for k, n, idx in ((u, d, 0), (v, c, 1)):
            if (k, idx) in clock:
                assert clock[k, idx] + 1 == n
            clock[k, idx] = n


def match(book, chart):
    sent, got = Counter(), Counter()
    for key, raw in book.items():
        u = int(key)
        for w in bytes.fromhex(raw):
            if w < 3:
                sent[u, chart[key][0][w]] += 1
            else:
                assert w < 6
                got[chart[key][1][w - 3], u] += 1
    assert sent == got
    return sent


def compare_pricing(row, anchor):
    assert row["source"] == anchor["ref"] and row["source"]["start"] == 1940
    assert G["CHARGE"]["check"](row["original"]) == -3
    ch = row["charts"]
    assert G["FOOTPRINT"].isdisjoint(MAP.values())
    for u in (*REMOTE, *GUIDE):
        assert ch[str(u)][0] == list(G["PEERS"](u))
    for old in G["WORKERS"]:
        u = MAP[old]
        original = [MAP[v] for v in G["PEERS"](old)]
        assert list(G["PEERS"](u)) in [original[i:] + original[:i] for i in range(3)]
    cal = row["calibration"]
    buyers = {MAP[u] for u in (*FOUR.keys(), G["D"], X)}
    assert set(map(int, cal["columns"])) == buyers
    totals = {}
    for u in buyers:
        all_paid = match(cal["columns"][str(u)], ch)
        delivered = Counter()
        for (payer, dest), n in all_paid.items():
            assert payer in REMOTE
            if dest in OUT:
                delivered[dest] += n
        assert delivered.total() == 822
        # Full turns and working inventories really are restored after the bid.
        for v in REMOTE:
            issued = sum(n for (a, b), n in all_paid.items() if a == v)
            heard = sum(n for (a, b), n in all_paid.items() if b == v)
            assert issued - heard == 822 * int(v == u) and issued % 3 == 0
        totals[u] = [sum(delivered[v] for v in group) for group in GROUPS]
    gain, det = G["METER"]["BASE"]["solve"](
        [totals[MAP[u]] for u in FOUR], [822 * FOUR[u] for u in FOUR]
    )
    assert det and gain == [3, 3, -3, -4]
    assert totals[P] == [9, 63, 18, 246] and totals[Y] == [3, 21, 6, 630]
    assert [
        sum(a * b for a, b in zip(totals[u], gain, strict=True)) / Fraction(822)
        for u in (P, Y)
    ] == [-1, -3]
    cases = row["cases"]
    assert set(cases) == {"real", "restocked", "vacant"}
    assert cases["real"] == cases["restocked"]
    assert not cases["vacant"]["tickets"] and not cases["vacant"]["captures"]
    real = cases["real"]
    clock = {}
    for what, *data in row["prep"]:
        assert what == "turn"
        ticket(data[0], ch, clock)
    for t in real["tickets"]:
        ticket(t, ch, clock)
    assert [t[:2] for t in real["tickets"]] == [
        list(pair) for pair in zip(GUIDE, (*GUIDE[1:], END))
    ]
    assert all(row["opening"][str(u)][0] == 1 for u in GUIDE)
    assert (
        real["end"][str(X)][0] == 0
        and real["end"][str(P)][0] == real["end"][str(Y)][0] == 1
    )
    for at in (P, Y):
        for setting, card in real["captures"][str(at)].items():
            assert setting in ("split", "merged") and card["release"] == card["fresh"]
            assert not card["held"]
            stages = match(card["release"], ch)
            expected = (
                ([P, Y, END] if setting == "merged" else [P, B])
                if at == P
                else [Y, END]
            )
            assert stages == Counter(zip(expected, expected[1:]))
            assert all(n == 1 for n, _ in card["standard"].values())

    # After the P→Y payment P has its initial surplus-free holding, and a
    # changed door. Conservation gives h(P)−h(Y) at this particular P cut.
    hp, hy = [
        sum(a * b for a, b in zip(totals[u], gain, strict=True)) / Fraction(822)
        for u in (P, Y)
    ]
    assert hp - hy == 2
    assert row["opening"][str(P)] == [1, 0] and real["end"][str(P)] == [1, 1]

    def p_jobs(capture, setting):
        return [
            item[1][1]
            for item in real["captures"][str(capture)][setting]["preparation"]
            if item[0] == "turn" and item[1][0] == P
        ]

    assert p_jobs(P, "split") == [Y] and p_jobs(Y, "split") == []
    assert p_jobs(P, "merged") == [] and p_jobs(Y, "merged") == [
        B,
        MAP[G["METER"]["N"]],
    ]


def phase_survey(row, ensemble, configurations):
    assert ensemble["source"] == row["source"] and ensemble["setup"] == row["prep"]
    assert ensemble["path"] == row["cases"]["real"]["tickets"]
    chart = row["charts"]
    outputs = {}
    for buyer in (P, Y):
        shot = ensemble["results"][str(buyer)]
        assert len(shot["shots"]) == len(configurations) == 2466
        assert (
            shot["setup"]
            == row["cases"]["real"]["captures"][str(buyer)]["split"]["preparation"]
        )
        assert {u: shot["standard"][u] for u in map(str, REMOTE)} == row["cases"][
            "real"
        ]["captures"][str(buyer)]["split"]["standard"]
        hands = {int(u): v[1] for u, v in shot["standard"].items()}
        clock = {int(u): v.copy() for u, v in shot["initial"].items()}
        result = Counter()
        terminals = set()

        def issue(u, send, receive):
            v = chart[str(u)][0][send]
            assert (
                send == hands[u]
                and 3 <= receive < 6
                and chart[str(v)][1][receive - 3] == u
            )
            hands[u] = (send + 1) % 3
            clock[u][0] += 1
            clock[v][1] += 1
            return v

        for desired, (setup, pulse) in zip(configurations, shot["shots"], strict=True):
            words = iter(bytes.fromhex(setup))
            for u, k in zip(REMOTE, desired, strict=True):
                while hands[u] != k:
                    issue(u, next(words), next(words))
            assert next(words, None) is None
            u = buyer
            raw = bytes.fromhex(pulse)
            for send, receive in zip(raw[::2], raw[1::2], strict=True):
                assert u in REMOTE
                u = issue(u, send, receive)
            assert u in OUT
            result[u] += 1
            terminals.add(tuple(hands[u] for u in REMOTE))
        assert terminals == set(configurations)
        assert {str(u): v for u, v in clock.items()} == shot["final"]
        totals = [sum(result[v] for v in group) for group in GROUPS]
        assert totals == [
            3 * n for n in ([9, 63, 18, 246] if buyer == P else [3, 21, 6, 630])
        ]
        assert sum(WEIGHTS.get(k, 0) * v for k, v in result.items()) == (
            -1 if buyer == P else -3
        ) * len(configurations)
        outputs[buyer] = result
    # Equal prior on the paid catch at P or Y; the best single observed outer
    # payee guess always chooses the more frequent source for that receiver.
    p, y = outputs[P], outputs[Y]
    return Fraction(sum(max(p[v], y[v]) for v in OUT), 2 * len(configurations)), p, y


def main():
    a = load(HERE / "books.json.gz")
    b = load(HERE / "phases.json.gz")
    bench = load(HERE.parent / "books.json.gz")
    assert set(a) == set(b) == {f"{s}/{w}" for s in (-1, 1) for w in (3, 4)}
    common = None
    configs = G["phases"]()
    for key, row in a.items():
        compare_pricing(row, bench[key.split("/")[0] + "/flight"])
        observed = phase_survey(row, b[key], configs)
        if common is None:
            common = observed
        assert common == observed
    accuracy, p_counts, y_counts = common
    assert [sum(counts[v] for v in GROUPS[-1]) for counts in (p_counts, y_counts)] == [
        738,
        1890,
    ]
    assert accuracy == Fraction(201, 274)
    print(
        "Four direct preparations: X emptied, eight contacts to P, nine to Y, ten to the final job."
    )
    print(
        "Each disjoint receiver's complete 2,466-phase purchase reads P = -1, Y = -3; local replacements match."
    )
    print(
        "Blind single outer payee, balanced sources and uniformly enrolled phases:",
        common[0],
    )


if __name__ == "__main__":
    assert __debug__
    main()
