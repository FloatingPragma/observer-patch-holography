"""Check every bid at the donors, including non-winning arms, from local receipts."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
(A, B, M, W, K, PAYEE, DONORS, PROBES, read, incoming, load, payment) = (
    BASE[k]
    for k in (
        "A",
        "B",
        "M",
        "W",
        "K",
        "PAYEE",
        "DONORS",
        "PROBES",
        "read",
        "incoming",
        "load",
        "payment",
    )
)
S = 32676982


def job(roster, probe, close):
    hear = incoming(roster, W, probe, close)
    assert hear in ([K], [M, K])
    success = hear == [M, K]
    assert incoming(roster, PAYEE, probe, close) == ([W] if success else [])
    return success


def audit(roster, initial, sequence):
    # Reconstruct the joint endpoint, including every local admission date.
    state = initial
    words = {u: b"" for u in roster}
    billing = {u: [] for u in roster}
    for funds, book in sequence:
        for u in funds:
            billing[u].append(len(words[u]))
        state = read(roster, state, funds, book)
        for u, text in book.items():
            words[int(u)] += bytes.fromhex(text)
    return state, words, billing


def paired():
    menu = {"", "A", "B", "AB"}
    for direct, data in zip(
        load(HERE / "paid.json.gz"), load(HERE / "balance.json.gz"), strict=True
    ):
        initial = {
            int(u): tuple(v) for u, v in direct["tests"]["normal"]["first"].items()
        }
        roster = {int(u): v for u, v in data["roster"].items()}
        assert all(direct["roster"][str(u)] == v for u, v in roster.items())
        assert set(data["tests"]) == menu
        conclusion = None
        for key, row in data["tests"].items():
            assert set(row["trials"]) == menu
            base = direct["tests"]["normal"]["rows"][key]
            assert row["capture"] == base["capture"]
            results = {}
            for bid, (top, probe, close) in row["trials"].items():
                terminal = audit(
                    roster,
                    initial,
                    [
                        ([DONORS[c] for c in key], row["capture"]),
                        ([DONORS[c] for c in bid], top),
                        (PROBES, probe),
                        ([K], close),
                    ],
                )
                if job(roster, probe, close):
                    results[bid] = terminal
            assert set(results) == {b for b in menu if set(b + key) == set("AB")}
            price = payment(roster, base)
            winners = [b for b in results if len(b) == price]
            assert len(winners) == 1 and min(map(len, results)) == price
            endpoint = results[winners[0]]
            if conclusion is None:
                conclusion = endpoint
            assert endpoint == conclusion
    print(
        "Two remote supplies: unique minimum matches the M bid and every terminal book."
    )


def shared():
    calibrator = run_path(str(HERE.parents[1] / "charge/read.py"))
    ref = load(calibrator["HERE"] / "books.json.gz")
    q, _ = calibrator["calibrate"](ref)
    assert q[S] == q[A] == q[B] == 2
    launches = {"blank": [], "one": [1], "pair": [1, 1], "joint": [2], "extra": [3]}
    data = load(HERE / "shared.json.gz")
    assert len(data) == 2
    for rev, d in enumerate(data):
        roster = {int(u): v for u, v in d["roster"].items()}
        for u, (peers, channels) in roster.items():
            assert peers == ref["rosters"][0][str(u)][0] and channels == sorted(
                peers, reverse=not rev
            )
        assert set(d["tests"]) == {"shared", "shared_break"}
        for mode, panel in d["tests"].items():
            initial = {int(u): tuple(v) for u, v in panel["first"].items()}
            assert all(n == int(u not in (A, B, M, W)) for u, (n, h) in initial.items())
            assert roster[S][0][initial[S][1]] == 32676977
            assert set(panel["rows"]) == set(launches)
            endpoints = {}
            for key, row in panel["rows"].items():
                setup = [
                    ([S] * n, word)
                    for n, word in zip(launches[key], row["capture"], strict=True)
                ]
                rested, earlier, _ = audit(roster, initial, setup)
                assert not earlier[W] and not earlier[M]
                assert (rested[A][0], rested[B][0]) == (
                    int(key not in ("blank", "one")),
                    int(key != "blank"),
                )
                assert (rested[A][1], rested[B][1]) == (initial[A][1], initial[B][1])
                assert all(n <= 1 for n, h in rested.values())
                assert len(row["tests"]) == 3
                outcomes = []
                for price, (more, probe, close) in enumerate(row["tests"]):
                    assert len(more) == price
                    endpoint = audit(
                        roster,
                        initial,
                        setup
                        + [([S], word) for word in more]
                        + [(PROBES, probe), ([K], close)],
                    )
                    verdict = job(roster, probe, close)
                    if verdict and not any(outcomes):
                        endpoints[key] = (price, endpoint)
                    outcomes.append(verdict)
                assert outcomes == sorted(outcomes)
            if mode == "shared_break":
                assert not endpoints
                continue
            assert set(endpoints) == set(launches)
            assert [endpoints[k][0] for k in launches] == [2, 1, 0, 0, 0]
            empty, one, pair, joint, extra = (endpoints[k][1] for k in launches)
            assert empty == one == pair
            assert joint[:2] == pair[:2]
            assert joint[2][S] == [0, 0] and pair[2][S] == [0, 1]
            assert extra[0][32676981][0] == 1 and 32676981 not in pair[0]
            assert len(pair[1][W]) == 3 and pair[1][PAYEE]
    print(
        "One remote supply: 2, 1, 0. Identical local histories at minimum. Broken lead: no success."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    paired()
    shared()
