"""Score the first actual fork and the old catcher's terminal reading."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))


def main():
    calibration = F["load"]("calibration")
    held = F["load"]("held")
    spec = json.loads((HERE / "forecast.json").read_text())
    assert spec == F["forecasts"]()
    assert held["trials"].keys() == spec.keys()
    assert (
        held["sink"] == calibration["sink"] and held["remote"] == calibration["remote"]
    )
    roster = {int(u): row for u, row in held["roster"].items()}
    for u, row in calibration["roster"].items():
        if int(u) in roster:
            assert row == roster[int(u)]
    reader = F["RECORD"]["FLIGHT"]["recorded_route"]
    old = F["RECORD"]["flights"]()[0]["202/1477", 96, 9, 5]
    opening = held["trials"]["blank"][0]["9"][0]
    stats, indices = Counter(), Counter()
    for name, (funding, words) in held["trials"].items():
        prior = calibration["trials"][name][1]
        assert funding == {"9": [opening + len(bytes.fromhex(prior.get("9", ""))), 1]}
        actual, _ = reader(9, words, roster, held["sink"])
        j = next((i for i, (a, b) in enumerate(zip(old, actual)) if a != b), None)
        if j is None:
            assert len(actual) >= len(old)
            kind = "identical" if actual == old else "continue"
            reading = [kind, len(old) - 1, old[-1]]
        else:
            assert j > 0
            u, v = actual[j - 1 : j + 1]
            doors = [op for op in bytes.fromhex(words[str(u)]) if op < 3]
            visit = actual[: j - 1].count(u)
            door = doors[visit]
            assert roster[u][0][door] == v
            reading = ["fork", j - 1, u, door, v]
            indices[j - 1] += 1
        assert reading == spec[name], (name, reading, spec[name])
        stats[reading[0]] += 1
        if name in ("clocks", "catcher", "remote", "blank"):
            print(
                name, reading, "transfers", len(actual) - 1, "last receiver", actual[-1]
            )
    assert stats == {"fork": 67, "identical": 2, "continue": 1}
    print(
        "70 forecasts matched. Number of common transfers before a fork:",
        sorted(indices.items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
