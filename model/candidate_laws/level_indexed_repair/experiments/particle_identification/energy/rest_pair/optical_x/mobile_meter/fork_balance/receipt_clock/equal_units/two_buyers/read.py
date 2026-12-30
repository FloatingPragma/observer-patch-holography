"""Check both physical purchases, then classify from the two observers' bills."""

import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECEIVER, K, R = 32676864, 32676871, 32674305
W, N, P, Z, T, Y, C = (
    32670721,
    33358336,
    33363969,
    33358343,
    33363973,
    33360896,
    33358338,
)
SITES = dict(T=T, Z=Z, C=C, N=N, W=W, P=P, Y=Y)
PAIRS = tuple("".join(x) for x in combinations_with_replacement("TZCN", 2))


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def observed(row):
    """The classifier gets two actual top-up bills and no source address."""
    return row["z"]["grants"], row["o"]["grants"]


def discount(bills):
    return 2 - sum(bills)


def physical(row, graph, crew, gate, label):
    triggered = "closing_tick" in row
    peers = {int(u): g[0] for u, g in graph.items()}
    incoming = {int(u): g[1] for u, g in graph.items()}
    holdings = {int(u): s for u, (s, d) in row["initial"].items()}
    hands = {int(u): d for u, (s, d) in row["initial"].items()}
    assert all(holdings[u] == 1 for u in (*crew, K, Z))
    # Released optical P and a fresh local input have separate custody entries
    # at acquisition. Subsequent contacts can test which purchase they support.
    sources = (
        ()
        if label == "blank"
        else (P,)
        if label == "catch"
        else tuple(SITES[ch] for ch in label)
    )
    for u in sources:
        holdings[u] = holdings.get(u, 0) + 1
    clock = {int(u): list(v) for u, v in row["start"].items()}
    words = {u: bytearray() for u in peers}

    def issue(u):
        assert holdings[u] >= 2
        k = hands[u]
        v = peers[u][k]
        assert v is not None
        bankcode = 3 + incoming[v].index(u)
        words[u].append(k)
        words[v].append(bankcode)
        holdings[u] -= 1
        holdings[v] = holdings.get(v, 0) + 1
        hands[u] = (k + 1) % 3
        clock[u][0] += 1
        clock[v][1] += 1
        return [u, v, k, bankcode, clock[u][0], clock[v][1]]

    def check_bid(u, invoice):
        required = int(holdings[u] < 2)
        assert invoice["grants"] == required
        holdings[u] += required
        assert issue(u) == invoice["ticket"]

    def check_words(data):
        assert {int(u): bytes.fromhex(s) for u, s in data.items()} == {
            u: v for u, v in words.items() if v
        }

    check_bid(Z, row["z"])
    holdings[row["z"]["ticket"][1]] -= 1
    check_words(row["early"])
    for page in words.values():
        page.clear()
    for step in range(gate + 1):
        if step:
            if step == gate and not triggered:
                assert row["removed"] == holdings[RECEIVER] - 1
                holdings[RECEIVER] = 1
            holdings[T] += 1
        while any(holdings[u] > 1 for u in crew):
            for u in crew:
                while holdings[u] > 1:
                    issue(u)
        if step == gate and not triggered:
            check_bid(RECEIVER, row["o"])
        holdings[K] += 3
        for _ in range(3):
            ticket = issue(K)
            if not triggered or ticket[1] != RECEIVER:
                continue
            if step == gate - 1:
                assert (
                    row["opening_tick"] == ticket
                    and row["removed"] == holdings[RECEIVER] - 1
                )
                holdings[RECEIVER] = 1
            elif step == gate:
                assert row["closing_tick"] == ticket
                holdings[RECEIVER] -= 1
                check_bid(RECEIVER, row["o"])
    assert row["o"]["ticket"][1] == W
    check_words(row["books"])
    owords = bytes(words[RECEIVER])
    tick = 3 + incoming[RECEIVER].index(K)
    assert owords.count(tick) == gate + 1
    priced = row["o"]["ticket"][2]
    assert tuple(owords[-2:]) == ((tick, priced) if triggered else (priced, tick))
    if triggered:
        assert row["closing_tick"][4] - row["opening_tick"][4] == 3
        assert row["closing_tick"][5] - row["opening_tick"][5] == 1 + int(
            row["o"]["grants"] == 0
        )
    return owords


def main():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parents[1] / "books.json.gz")
    before = load(HERE / "before.json.gz")
    assert set(data) == set(before) == set(old) == {"5/1", "6/-1"}
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "two-buyer-charge-reading" and deck["rows"] == [
        "OW-01",
        "OW-12",
    ]
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]] == [
        ["1", "0"],
        ["1 / 1", "0 / 0"],
        ["+2", "+1"],
    ]
    for key, sample in data.items():
        archived = old[key]
        assert (
            sample["flight"] == archived["flight"]["tickets"]
            and sample["flight"][-1][1] == P
        )
        # The acquisition explicitly issues working sites in this order.
        crew = (T, 33363974, P, Y, R, N)
        assert Z not in crew and C not in crew
        assert (
            sample["graph"] == before[key]["graph"]
            and sample["flight"] == before[key]["flight"]
        )
        paired = {}
        for gate in (134, 135):
            observations = {}
            books = {}
            for label in ("blank", "catch", *SITES, *PAIRS):
                row = sample["trials"][f"{gate}/{label}"]
                books[label] = physical(row, sample["graph"], crew, gate, label)
                observations[label] = observed(row)
                previous = before[key]["trials"][f"{gate}/{label}"]
                prior = physical(previous, sample["graph"], crew, gate, label)
                assert (
                    prior[:-2] == books[label][:-2]
                    and prior[-2:] == books[label][-2:][::-1]
                )
                assert observed(previous) == observations[label]
                paired.setdefault(label, []).append(observations[label])
            for cohort in (sample, before[key]):
                trials = cohort["trials"]
                assert trials[f"{gate}/ZZ"] == trials[f"{gate}/ZC"]
                assert trials[f"{gate}/P"] == trials[f"{gate}/catch"]
            assert books["C"] == books["Z"] == books["blank"]
            assert (
                observations["P"] == observations["catch"]
                and books["P"] == books["catch"]
            )
            print(key, gate, observations)
            if gate == 134:
                for label, credits in (("T", (135, 137)), ("Z", (135, 136))):
                    trial = sample["trials"][f"{gate}/{label}"]
                    assert (
                        trial["opening_tick"][5],
                        trial["closing_tick"][5],
                    ) == credits
                    assert (trial["opening_tick"][4], trial["closing_tick"][4]) == (
                        402,
                        405,
                    )
                assert all(
                    observations[k] == (1, 1) for k in ("P", "Y", "W", "catch", "blank")
                )
                assert [discount(observations[k]) for k in ("T", "Z", "C", "N")] == [
                    1,
                    1,
                    0,
                    0,
                ]
                assert (
                    observations["TT"] == observations["CC"]
                    and observations["ZZ"] == observations["Z"]
                )
                assert discount(observations["TZ"]) == 2
            else:
                assert [observations[k] for k in ("T", "Z", "C", "N")] == [
                    (1, 1),
                    (0, 0),
                    (1, 0),
                    (1, 1),
                ]
        assert paired["TT"] == paired["TN"] == paired["NN"] == [(1, 1), (1, 1)]


if __name__ == "__main__":
    assert __debug__
    main()
