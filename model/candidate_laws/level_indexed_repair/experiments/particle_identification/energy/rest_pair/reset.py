"""The coupled, single-output test, including the residual work comparison."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "endpoint.py"))
(A, B, M, W, K, DONORS, PROBES, read, load, job) = (
    BASE[k]
    for k in ("A", "B", "M", "W", "K", "DONORS", "PROBES", "read", "load", "job")
)
TARGET = {"A": A, "B": B}
MENU = ("", "A", "B", "AB")
ARMS = [{A, 32676893, 32676868}, {B, 32674335, 32674328}]


def verify(data):
    reference = load(HERE.parents[1] / "charge/books.json.gz")["rosters"][0]
    plain = load(HERE / "paid.json.gz")
    assert len(data) == 2
    for rev, d in enumerate(data):
        roster = {int(k): v for k, v in d["roster"].items()}
        assert set(d["tests"]) == {"flight", "local"}
        normal = plain[rev]["tests"]["normal"]
        for u, (doors, incoming) in roster.items():
            assert doors == reference[str(u)][0]
            assert incoming == sorted(doors, reverse=not rev)
        seen = {}
        references = []
        for kind, rows in d["tests"].items():
            assert set(rows) == set(MENU)
            winning = {}
            prices = {}
            rest = {}
            terminal = {}
            for key in MENU:
                row = rows[key]
                initial = {int(u): tuple(t) for u, t in row["first"].items()}
                assert all(
                    n == int(u not in (A, B, M, W)) for u, (n, j) in initial.items()
                )
                funding = DONORS if kind == "flight" else TARGET
                state = read(roster, initial, [funding[c] for c in key], row["capture"])
                if kind == "flight":
                    assert row["capture"] == normal["rows"][key]["capture"]
                else:
                    assert not row["capture"]
                rest[key] = state
                expected = rest[""].copy()
                for c in key:
                    u = TARGET[c]
                    assert expected[u][0] == 0
                    expected[u] = (1, expected[u][1])
                assert state == expected
                assert seen.setdefault(key, state) == state
                active = read(roster, state, PROBES, row["probe"])
                assert row["probe"] == normal["rows"][key]["probe"]
                assert len(row["tests"]) == 3
                for price, (bid, close, options) in enumerate(row["tests"]):
                    assert [bid, close] == normal["rows"][key]["tests"][price]
                    paid = read(roster, active, [M] * price, bid)
                    spent = read(roster, paid, [K], close)
                    assert set(options) == set(MENU)
                    # The last payer is W if the job succeeded, K otherwise.
                    # Two quiet visits preserve the next lane.
                    lane = 1 if str(BASE["PAYEE"]) in close else 0
                    results = {}
                    for local, words in options.items():
                        grants = [u if c in local else M for c, u in TARGET.items()]
                        results[local] = read(roster, spent, grants, words, lane)
                    endpoint = all_words(row["probe"], bid)
                    if job(roster, endpoint, close) and key not in prices:
                        prices[key] = price
                        winning[key] = spent
                        terminal[key] = results
            assert [prices[k] for k in MENU] == [2, 1, 1, 0]
            target = terminal[""]["AB"]
            references.append(target)
            budgets = {}
            for key in MENU:
                diff = {u for u in winning[key] if winning[key][u] != winning[""][u]}
                assert diff == set().union(
                    *(arm for c, arm in zip("AB", ARMS, strict=True) if c in key)
                )
                assert all(winning[key][u][0] == winning[""][u][0] for u in diff)
                matches = [local for local in MENU if terminal[key][local] == target]
                choice = "".join(c for c in "AB" if c not in key)
                assert matches == [choice]
                spend = Counter(
                    [*PROBES, K]
                    + [M] * prices[key]
                    + [u if c in choice else M for c, u in TARGET.items()]
                )
                assert spend[M] == 2
                assert spend.total() == 7 - len(key)
                assert (
                    sum(n for n, _ in target.values())
                    == sum(n for n, _ in rest[key].values()) + spend.total()
                )
                budgets[key] = spend
            assert budgets["AB"] + budgets[""] == budgets["A"] + budgets["B"]
            print(
                kind,
                rev,
                "unique meter prices",
                list(prices.values()),
                "restored costs",
                [v.total() for v in budgets.values()],
            )
        assert references[0] == references[1]


def all_words(a, b):
    return {k: a.get(k, "") + b.get(k, "") for k in a.keys() | b.keys()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "reset.json.gz"))
