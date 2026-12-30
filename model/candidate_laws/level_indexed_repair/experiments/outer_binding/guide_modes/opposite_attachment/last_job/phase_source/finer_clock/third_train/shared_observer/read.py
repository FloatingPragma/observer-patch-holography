"""Recover observer 33's clock mark and possible onward funding from local tickets."""

from collections import Counter
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "engine.py").is_file())
GRAVITY = LAW / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep"
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def audit(row, opening, chart, sink):
    # Each observer has its own ledger. Match its incoming transfers and
    # outgoing numbered tickets to the other endpoint without any simulator clock.
    pre = Counter(opening["stock"]) + Counter(opening["extra"])
    funds = {int(u): dict(entries) for u, entries in row["grants"].items()}
    parks = {tuple(x) for x in row["parked"]}
    sent, received, log = {}, {}, {}
    for u in sorted(set(map(int, row["books"])) | set(funds)):
        text = bytes.fromhex(row["books"].get(str(u), ""))
        bank = pre[u]
        hand = opening["hands"].get(str(u), 0)
        count = Counter()
        local = []
        for i in range(len(text) + 1):
            if i in funds.get(u, {}):
                bank += funds[u][i]
            if i == len(text):
                break
            op = text[i]
            assert 0 <= op < 6
            if op < 3:
                assert hand == op and bank >= 2
                v = chart[u][0][op]
                count[u, v] += 1
                key = (u, v, count[u, v])
                sent[key] = i
                local.append((key, True, bank))
                hand = (hand + 1) % 3
                bank -= 1
            else:
                v = chart[u][1][op - 3]
                count[v, u] += 1
                key = v, u, count[v, u]
                received[key] = i
                local.append((key, False, bank))
                bank += 1
            if (u, i) in parks:
                assert op >= 3 and u == 195 and v in (152, 242) and bank >= 2
                bank -= 1
        assert 0 <= bank <= 1
        assert all(0 <= k <= len(text) for k in funds.get(u, {}))
        log[u] = local
    assert {k for k in sent if k[1] != sink} == set(received)
    assert all(0 <= i < len(log[u]) for u, i in parks)
    return log, received


def candidates(key, log, received):
    """Possible next debits financed by this arrival under the one-resident convention."""
    v = key[1]
    assert v in (14, 29, 16, 33)
    i = received[key]
    if log[v][i][2] == 0:
        return [None]  # the arrival fills a vacancy
    out = []
    # None of these four stations ever receives a collector withdrawal.
    for nxt, issue, balance in log[v][i + 1 :]:
        if issue:
            out.append(nxt)
            if balance == 2:
                return out  # if still present it must now pay, being the only surplus
    return [*out, None]


def measure(row, opening, chart, sink):
    log, received = audit(row, opening, chart, sink)
    edge = (31, 14, 1)
    assert edge in received
    # The named incoming passage is uniquely funded from its identified launch
    # to 33 if each prior relay has exactly one possible onward debit.
    for destination in (29, 16, 33):
        options = candidates(edge, log, received)
        assert (
            len(options) == 1
            and options[0] is not None
            and options[0][1] == destination
        ), (edge, options)
        edge = options[0]
    start = received[edge]
    events = log[33]
    stop = next(i for i in range(start + 1, len(events)) if events[i][1])
    count = sum(
        not issue and key[0] == 52 for key, issue, _ in events[start + 1 : stop]
    )
    output = events[stop][0][1]
    candidates_at_33 = candidates(edge, log, received)
    words = [("out", key[1]) if issue else ("in", key[0]) for key, issue, _ in events]
    return count, output, candidates_at_33, words, events


def main():
    baseline = load(HERE.parents[2] / "tickets.json.gz")["cases"]
    gravitational = load(GRAVITY / "books.json.gz")["14/2"]
    early, late = (load(HERE / file) for file in ("books.json.gz", "later.json.gz"))
    same = load(HERE / "same_funding.json.gz")
    assert early["openings"] == late["openings"] and early["sink"] == late["sink"]
    for name in ("gravity", "356", "358"):
        open_ = early["openings"][name]
        assert (52 in open_["stock"]) == (name == "gravity") and 33 in open_["stock"]
        assert 33 not in open_["extra"]
        dark = early["runs"][name]["0"]
        if name == "gravity":
            assert (
                dark["books"] == gravitational["books"]
                and dark["grants"] == gravitational["grants"]
            )
        else:
            assert dark["books"] == baseline[name]["benches"]["short"]["combined"]
        assert late["runs"][name]["0"] == dark
        match = 3 if name == "gravity" else 4
        for data, when in (
            (early, "31 to 14"),
            (late, "14 to 29"),
            (same, "14 to 29 equal-grant control"),
        ):
            chart = {int(u): c for u, c in data["chart"].items()}
            assert chart[33] == [[52, 16, 54], [16, 52, 54]]
            assert chart[52] == [[79, 35, 33], [33, 35, 79]]
            menus = (
                {0, 1, 3, 4, 6, 7}
                if data is early
                else {0, match}
                if data is late
                else {7 - match}
            )
            assert set(map(int, data["runs"][name])) == menus
            for key, row in data["runs"][name].items():
                amount = int(key)
                assert row["grants"].get("52", []) == ([[0, amount]] if amount else [])
                assert {k: v for k, v in row["grants"].items() if k != "52"} == dark[
                    "grants"
                ]
                count, out, options, word, events = measure(
                    row, open_, chart, data["sink"]
                )
                if not amount:
                    assert count == 0 and out == 54 and len(options) == 1
                if amount == match:
                    if data is early:
                        assert word[:4] == [
                            ("in", 52),
                            ("out", 54),
                            ("in", 16),
                            ("out", 52),
                        ]
                        assert count == 0 and out == 52
                    else:
                        assert word[:4] == [
                            ("in", 16),
                            ("in", 52),
                            ("out", 54),
                            ("out", 52),
                        ]
                        assert [v[2] for v in events[:4]] == [1, 2, 3, 2]
                        assert count == 1 and out == 54
                        assert [k[1] for k in options] == [54, 52]
                if data is same:
                    assert (count, out) == ((1, 54) if name == "gravity" else (0, 54))
                    if name == "gravity":
                        assert word[:4] == [
                            ("in", 16),
                            ("in", 52),
                            ("out", 54),
                            ("out", 52),
                        ]
                        assert [k[1] for k in options] == [54, 52]
                print(
                    name,
                    when,
                    amount,
                    "grants: clock marks",
                    count,
                    "next payee",
                    out,
                    "possible payees of the arrival",
                    [k[1] if k else None for k in options],
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
