"""Compare actual local timing channels on the natural release and on paid radar copies."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RANGE = HERE.parents[1]
METERS = run_path(str(RANGE / "read.py"))
RADAR = run_path(str(RANGE / "radar/read.py"))
ARMS = ("C3", "blank")
STATIONS = (20, 115, 124)
QUIET = 27
CLOCK = {"20": "80", "115": "8380", "124": "84"}


def natural(cuts, carrier):
    measurements = []
    for arm in ARMS:
        source = carrier["rows"][arm]["modes"]["route"]
        f = source["formation"]
        for h in (*STATIONS, QUIET):
            assert not f["cut"].get(str(h)) and not f["rest"].get(str(h))
        shots = cuts["rows"][f"{arm}/0/20"]
        original = source["arms"]["20"]["words"]
        assert original == CLOCK
        assert METERS["flight"](
            20, dict(words=original, loss=0), carrier["roster"], []
        ) == [(20, 115, 16), (115, 124, 16)]
        clocks = []
        for k, frame in enumerate(shots):
            order = [
                tuple(frame["survey"]["local"][str(h)]) for h in (*STATIONS, QUIET)
            ]
            assert [row[1:] for row in order] == [
                (0, int(k >= 1)),
                (int(k >= 1), int(k >= 2)),
                (int(k >= 2), 0),
                (0, 0),
            ]
            clocks.append(order)
        measurements.append(clocks)
    assert measurements[0] == measurements[1]


def read_echo(data, cut, key):
    pair = []
    for arm in ARMS:
        trial = data["rows"][f"{arm}/0/20"][cut]
        start = trial["target"]
        assert start == STATIONS[cut]
        record = trial["shots"][key]
        anchor = int(key.split("/")[0])
        assert record["opening"][str(anchor)] == [0, 0]
        assert record["opening"][str(start)] == ([0, 0] if cut == 0 else [1, 0])
        obs = RADAR["observe"](
            record, anchor, start, data["roster"], data["sources"], arm
        )
        if obs is not None:
            assert not obs["preserved"]
        pair.append(obs)
    return pair


def main():
    cuts = METERS["load"](RANGE / "books.json.gz")
    carrier = METERS["load"](RANGE.parent / "carrier/books.json.gz")
    radar = RADAR["load"](RANGE / "radar/books.json.gz")
    assert cuts["sources"] == radar["sources"] == carrier["sources"]
    natural(cuts, carrier)
    print(
        "Both original flights: opening credits/debits all zero at 20, 115, 124 and 27; signed local words",
        CLOCK,
    )
    strong = []
    for k, date in enumerate((2, 5, 12)):
        front, blank = read_echo(radar, k, "27/12/6/0")
        assert front["ticks"] == blank["ticks"] == (0, date)
        assert front["legs"] == blank["legs"]
        strong.append(F(sum(front["ticks"]), 2))
        cheap = read_echo(radar, k, "27/6/2/0")
        if k == 2:
            assert cheap == [None, None]
            assert front["turn"] == blank["turn"] == 1
            assert front["legs"] == (
                [(27, 10, 1), (10, 101, 1), (101, 124, 1)],
                [(124, 115, 1), (115, 20, 2), (20, 27, 4)],
            )
        else:
            assert all(o["ticks"] == (0, date) for o in cheap)
    b, _ = cuts["sources"]
    assert b == 25
    front, blank = read_echo(radar, 0, "25/6/2/0")
    assert front["ticks"] == (0, 5) and blank["ticks"] == (0, 3)
    assert front["legs"] == blank["legs"]
    assert front["legs"] == (
        [(25, 30, 1), (30, 27, 1), (27, 20, 1)],
        [(20, 27, 1), (27, 30, 1), (30, 25, 2)],
    )
    for arm, expected in zip(ARMS, ([2, 30, 12, 2, 30], [2, 30, 30]), strict=True):
        shot = radar["rows"][f"{arm}/0/20"][0]["shots"]["25/6/2/0"]
        local, _, _ = RADAR["ordered"](shot["words"], radar["roster"])
        through_echo = local[25][: local[25].index((30, 25, 2)) + 1]
        assert [u for u, v, _ in through_echo if v == 25] == expected
    assert strong == [1, F(5, 2), 6]
    u, v = strong[1] - strong[0], strong[2] - strong[1]
    assert v / u == F(7, 3)
    print(
        "27's funded echoes: 0→2, 0→5, 0→12 in both arms. Three independent midpoint estimates:",
        strong,
    )
    print("25's paid control at the first cut: 0→5 with C3, 0→3 with vacant C.")
    # Positive physical datings of the unassisted jobs illustrating the remaining freedom.
    # The tuple lists 20's issue, 115's receipt, 115's issue and 124's receipt.
    for duration in (F(1, 4), F(1), F(2)):
        dates = [0, 1, 1 + duration / 2, 1 + duration]
        assert (
            all(a < b for a, b in zip(dates, dates[1:]))
            and dates[-1] - dates[1] == duration
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
