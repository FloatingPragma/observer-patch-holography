"""Decode the paid jobs, local credits and replacement paths from bilateral compact words."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
exp = run_path(str(HERE / "programs.py"))
base = exp["base"]
source = exp["programs"]
prior = base["r"]["past"]
load = base["r"]["load"]
PROBE, BUYER, X, FAR = (exp[k] for k in ("PROBE", "BUYER", "X", "FAR"))
WITNESS = 32674353
short = ("3B+W", "3B+T", "3B+TT", "3B+LR")
held = ("2B+U", "2B+D", "B+UU", "B+UD", "B+DD")


def word(words, site, reverse):
    out = prior["C"](site)
    inc = prior["incoming"](site, reverse)
    page = bytes.fromhex(words.get(str(site), ""))
    return tuple(("pay", out[v]) if v < 3 else ("receive", inc[v - 3]) for v in page)


def quote(bank, offers, site, reverse):
    assert len(offers) in (1, 2)
    for amount, receipt in enumerate(offers, 1):
        prior["replay"](bank, {site: amount}, receipt, reverse, 2)
        jobs = [v for action, v in word(receipt, site, reverse) if action == "pay"]
        if amount < len(offers):
            assert not jobs
        else:
            assert len(jobs) == 1
    return len(offers), jobs[0]


def at(cut, row, name, reverse):
    prefix, shots = row
    before, *_ = prior["replay"](cut, source[name], prefix, reverse)
    assert shots["dark"] == {}
    prior["replay"](before, {}, shots["dark"], reverse)
    prior["replay"](before, {PROBE: 12}, shots["bright"], reverse)
    after, *_ = prior["replay"](before, {X: 1}, shots["single"], reverse)
    tq = quote(before, shots["buyer"], BUYER, reverse)
    pq = quote(before, shots["probe"], PROBE, reverse)
    pre = quote(before, shots["far_before"], FAR, reverse)
    post = quote(after, shots["far_after"], FAR, reverse)
    assert tq[0] == pq[0] == 1 and pre[0] == 2 and pre[1] == post[1]
    buyer = word(shots["bright"], BUYER, reverse)
    witness = word(shots["bright"], WITNESS, reverse)
    return (
        sum(kind == "receive" for kind, _ in buyer),
        buyer,
        witness,
        tq,
        pq,
        pre[0] - post[0],
    )


def check(mode, rows, initial, archive):
    reverse = mode == "opposite"
    assert rows.keys() == source.keys()
    result = {}
    for key, row in rows.items():
        for old, funds in base["programs"].items():
            if source[key] == funds:
                assert row[0] == archive[old][0]
        result[key] = at(initial, row, key, reverse)
    n = {k: v[0] for k, v in result.items()}
    books = {k: v[1] for k, v in result.items()}
    hist = {k: v[2] for k, v in result.items()}
    assert [n[k] for k in short] == [5, 2, 6, 6]
    assert n["UD"] - n["BB"] == 1
    assert [n[k] - n["BBB"] for k in held] == [0, 0, 0, 0, 3]
    assert [n[k] - n["BBB"] for k in ("UUD", "UDD")] == [0, 0]
    assert all(
        result[k][3:5] == result["BBB"][3:5] for k in (*short, *held, "UUD", "UDD")
    )
    assert books["2B+U"] == books["BBB"] == books["3B+T"]
    assert books["B+DD"] == books["3B+W"]
    assert len({books[k] for k in ("3B+TT", "3B+LR", "3B+WW", "3B+WT")}) == 1
    assert [result[k][-1] for k in short] == [0, 1, 1, 0]
    assert rows["3B+W"][1]["single"] == rows["3B+LR"][1]["single"]
    assert rows["3B+T"][1]["single"] == rows["3B+TT"][1]["single"]
    assert "receive" in [v[0] for v in word(rows["3B+T"][1]["single"], FAR, reverse)]
    for left, right in (("UUD+LR", "3B+WT"), ("UDD+LR", "3B+TT")):
        assert rows[left][1] == rows[right][1]

    three = [hist[k][2:4] for k in ("BBB", "2B+U", "2B+D")]
    assert all(
        hist[k][0:2] == (("receive", 32676936), ("pay", 32674358))
        for k in ("BBB", "2B+U", "2B+D")
    )
    assert three[1] == (("receive", 32676936), ("pay", 32674400))
    assert three[2] == (("receive", 32674400), ("pay", 32674400))
    if mode in ("pulse", "opposite"):
        assert all(t == "receive" for t, _ in three[0]) and len(set(three)) == 3
        assert hist["3B+W"] != hist["3B+T"] and hist["3B+TT"] == hist["3B+LR"]
        assert (
            hist["2B+U"] == hist["B+UU"]
            and hist["3B+T"] == hist["3B+WT"] == hist["3B+WW"]
        )
    else:
        assert hist["BBB"] == hist["2B+U"] and hist["3B+TT"] != hist["3B+LR"]
    print(
        mode,
        "W,T,2T,L+R",
        [n[k] for k in short],
        "held increments",
        [n[k] - n["BBB"] for k in held],
    )


def nearby(data, initial, principal):
    guide = prior["guide"]
    complete = []
    openings = {}
    for length in range(17):
        flight, rows = data[str(length)]
        payer = guide[-1 - length]
        arrived, *_ = prior["replay"](initial, {payer: 1}, flight, False)
        if length in (7, 8):
            openings[length] = arrived
        route = guide[-length - 1 :]
        for j, v in enumerate(route):
            expected = ([] if j == 0 else [("receive", route[j - 1])]) + (
                [] if j == length else [("pay", route[j + 1])]
            )
            assert list(word(flight, v, False)) == expected
        assert len(flight) == (0 if length == 0 else length + 1)
        hits = []
        for key, (pre, offers, pulse) in rows.items():
            before, *_ = prior["replay"](arrived, source[key], pre, False)
            assert quote(before, offers, WITNESS, False) == (1, 32674358)
            prior["replay"](before, {PROBE: 12}, pulse, False)
            hits.append(
                word(pulse, WITNESS, False)
                == word(principal[key][1]["bright"], WITNESS, False)
            )
            if length in (7, 8) and key == "BBB":
                assert word(pre, 32676971, False) == ()
                expected = (
                    (("receive", 32676986), ("pay", 32676986))
                    if length == 7
                    else (
                        ("receive", 32676986),
                        ("pay", 32676974),
                        ("receive", 32676974),
                        ("pay", 32676948),
                    )
                )
                assert word(pulse, 32676971, False) == expected
        if all(hits):
            complete.append(length)
    short, long = openings[7], openings[8]
    assert short[0] == long[0] and short[2] == long[2]
    changed = {
        j
        for j in short[1].keys() | long[1].keys()
        if short[1].get(j, 0) != long[1].get(j, 0)
    }
    assert changed == {32676971}
    assert complete == list(range(8, 17)) and guide[-9] == 32676971
    print("All seven full witness words restored from lengths", complete)


def main():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parents[1] / "parts.json.gz")
    zero = load(HERE.parent / "books.json.gz")
    assert data.keys() == original.keys() == zero.keys() and len(data) == 4
    for mode, rows in data.items():
        check(mode, rows, prior["start"](mode, original[mode]["launch"]), zero[mode])
    nearby(
        load(HERE / "nearby.json.gz"),
        prior["start"]("empty", original["empty"]["launch"]),
        data["pulse"],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the receipts.")
    main()
