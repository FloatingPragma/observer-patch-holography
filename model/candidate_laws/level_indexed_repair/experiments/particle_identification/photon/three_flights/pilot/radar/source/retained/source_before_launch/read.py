"""Recover the preparation, blinded next-door forecast and two local clock readings."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "common_clock/read.py"))
R = G["R"]
load, signed = G["load"], G["signed"]
SOURCE, RELAY = 1943, 1940


def price(site, offers):
    successful = []
    for n, offer in enumerate(offers):
        log, parents = signed(offer, False)
        if not log:
            assert not parents
            continue
        (((v, j), payment),) = parents.items()
        assert j == 0 and payment == (site, 0) and len(log) == 2
        assert log[site] == [("out", v, 0)] and log[v] == [("in", site, 0)]
        successful.append((n, v))
    assert [n for n, _ in successful] in ([1, 2], [2])
    assert len({v for _, v in successful}) == 1
    return successful[0]


def verify_source(case, row):
    assert row["added_to_seat"] == 0
    assert price(SOURCE, row["source_before"]) == (1, 1938)
    assert price(SOURCE, row["source_after"]) == (2, 1938)
    book, _ = signed(row["prep"], False)

    def data(site, direction):
        return [v for d, v, _ in book.get(site, []) if d == direction]

    count = {"none": 0, "once": 1, "twice": 2, "thrice": 3, "direct": 0, "blocked": 2}[
        case
    ]
    assert data(SOURCE, "out") == [1938, RELAY, 1936] * count
    assert data(RELAY, "in") == [SOURCE] * count
    admitted = 2 if case == "direct" else 0 if case == "blocked" else count
    assert data(RELAY, "out") == [2035, SOURCE, 1947][:admitted]
    assert all(not data(u, "out") for u in set(book) - {SOURCE, RELAY})
    price_paid, door = price(RELAY, row["relay_after"])
    assert price_paid == 1 and door == (2035, SOURCE, 1947)[admitted % 3]
    return door


def check_shot(pages, tick, surveyed, prior):
    plain, dates = G["strip"](pages)
    path = R["free_path"](plain, 1950)
    assert dates[1950][0] == tick
    baseline, duration = prior
    if surveyed == 2035:
        assert path == baseline
        assert dates[1950] == [tick, tick + duration]
        return "ordinary"
    if surveyed == SOURCE:
        assert path == [1950, 1947, RELAY, SOURCE]
        assert dates[1950] == [tick]
        return "capture"
    assert surveyed == 1947
    assert path == [1950, 1947, RELAY, 1947, 1950]
    assert dates[1950] == [tick, tick + 2]
    incoming = [
        d
        for e, d in zip(signed(plain, False)[0][1947], dates[1947], strict=True)
        if e[0] == "in"
    ]
    assert len(incoming) == 2 and incoming[1] - incoming[0] == 1
    return "reversal"


def main():
    data = load(HERE / "shots.json.gz")
    reference = load(HERE.parent / "common_clock/clocks.json.gz")
    count = {}
    for sector in (2, 4):
        baseline = R["free_path"](reference[f"{sector}/1/1603"]["shots"]["0"], 1950)
        duration = (len(baseline) - 1) // 2
        assert (sector, duration) in ((2, 19), (4, 23)) and SOURCE not in baseline
        for case in ("none", "once", "twice", "thrice", "blocked", "direct"):
            row = data[f"{sector}/{case}"]
            door = verify_source(case, row)
            assert not G["strip"](row["off"])[0]
            for tick in (2, 5):
                readout = check_shot(
                    row["shots"][str(tick)], tick, door, (baseline, duration)
                )
                count[readout] = count.get(readout, 0) + 1
        assert data[f"{sector}/twice"]["shots"] == data[f"{sector}/direct"]["shots"]
        assert data[f"{sector}/blocked"]["shots"] == data[f"{sector}/none"]["shots"]
        for tick in ("2", "5"):
            third, ordinary = (
                data[f"{sector}/{case}"]["shots"][tick] for case in ("thrice", "none")
            )
            assert (
                third["1950"] == ordinary["1950"] and third["1947"] != ordinary["1947"]
            )
            assert G["strip"](third)[0] == G["strip"](ordinary)[0]
    assert count == {"ordinary": 12, "capture": 4, "reversal": 8}
    print(
        f"24 matched forecasts per collar: {count}. Reversal clocks: 2 marks at 1950, 1 at 1947."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
