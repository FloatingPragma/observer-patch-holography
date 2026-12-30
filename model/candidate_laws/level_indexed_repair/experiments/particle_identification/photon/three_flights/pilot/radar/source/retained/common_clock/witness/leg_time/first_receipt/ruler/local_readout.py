"""Apply one receipt-based calibration to the nearby clocks and the returning signals."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "finite.py"))


def elapsed(word, first, last, raw_step):
    assert word[first][0] == word[last][0] == "in" and first < last
    segment = word[first + 1 : last + 1]
    return raw_step * sum(Q(1) if d == "in" else Q(1, 2) for d, _ in segment)


def main():
    model = C["C"]
    period = model["load"](HERE / "feedback/period.json.gz")

    def unit(u):
        terms = [Q(1) if d == "in" else Q(1, 2) for d, _ in C["word"](period, u)]
        return 2 / sum(terms)

    assert unit(C["F"]) == unit(C["R"]) == Q(4, 9)
    assert unit(1950) == 1
    observations = model["load"](HERE / "reports.json.gz")
    for key, raw in observations.items():
        _, _, _, sector, target = map(int, key.split("/"))
        word = C["word"](raw, 1950)
        send = word.index(("out", 1947))
        first = word.index(("in", 1945), send)
        last = word.index(("in", 1949), first)
        date = elapsed(word, first, last, unit(1950))
        assert (
            date
            == {(2, 1603): 19, (4, 1603): 23, (2, 189): 20, (4, 189): 24}[
                sector, target
            ]
        )
        print(key, "first post-launch pilot receipt to returned signal", date)
    baseline = observations["128/0/0/4/1603"]
    f, r = (C["word"](baseline, u) for u in (C["F"], C["R"]))
    assert [
        elapsed(f, 1, 4, unit(C["F"])),
        elapsed(r, 1, 2, unit(C["R"])),
        elapsed(f, 4, 7, unit(C["F"])),
        elapsed(r, 2, 7, unit(C["R"])),
    ] == [Q(8, 9), Q(4, 9), Q(10, 9), Q(14, 9)]
    answers = model["load"](HERE / "feedback/marks.json.gz")["437/637"]
    guide = C["word"](answers, 1950)
    marks = [i for i, e in enumerate(guide) if e == ("in", 1945)]
    assert elapsed(guide, marks[436], marks[437], unit(1950)) == Q(5, 2)
    assert elapsed(guide, marks[436], marks[636], unit(1950)) == Q(403, 2)
    print(
        "Weighted clock across 200 received pilot periods containing one reply",
        Q(403, 2),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
