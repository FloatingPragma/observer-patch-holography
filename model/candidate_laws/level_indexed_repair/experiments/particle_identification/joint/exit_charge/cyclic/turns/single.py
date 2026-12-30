"""Cross the panels and ask two later paid questions after a single optical arrival."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "flight_read.py"))
LAB = FLIGHT["LAB"]
FIRST = "1236 6321 6231 3216 1324 1263 1236 3216 1263 1326".split()
SHIFTED = "6125 6521 6521 6215 6213 2165 5126 5216 6152 5216".split()
EXITS = "35 25 53 25 54 35 34 32 54 40".split()
SINGLE = {"A": (5, 2, 7, 0, 8), "B": (6, 3, 0, 8, 9)}
CATCHERS = (0, 1, 2, 5)


def resolve(data, shot, pair):
    def on(table, s):
        return "".join(table[s][CATCHERS.index(j)] for j in pair)

    decoder = {(on(FIRST, s), on(SHIFTED, s)): s for s in range(10)}
    assert len(decoder) == 10

    def panel(stage):
        result = ""
        for j in pair:
            u = data["rim"][j]
            pilot = data["pilots"][CATCHERS.index(j)]
            row = shot["roster"][str(u)][1]
            pos, = LAB["positions"](
                bytes.fromhex(shot[stage][str(u)]),
                3 + row.index(data["ring"][j]), 3 + row.index(pilot),
            )
            result += str(pos)
        return result

    return decoder[panel("final"), panel("shifted")]


def main():
    data = FLIGHT["load"](HERE / "single.json.gz")
    previous = FLIGHT["load"](HERE / "flights.json.gz")
    assert set(data["data"]) == set(previous["data"]) == {"5/1", "5/-1", "6/1", "6/-1"}
    for k in ("ring", "rim", "pilots", "routes"):
        assert data[k] == previous[k]
    for name, run in data["data"].items():
        assert run["source"] == previous["data"][name]["source"]
        shots = run["shots"]
        assert len(shots) == 30
        for switch, n in product("AB", range(5)):
            opening = (0, 1, 2, 4, 3)[n]
            prefix = switch + "/" + "A" * n + "/"
            direct = shots[prefix + "pass"]
            for mode in ("pass", switch, "catch"):
                key = prefix + mode
                shot = shots[key]
                assert "drives" in shot and len(shot["drives"]) == n
                for field in ("initial", "prep", "first", "drives", "starts", "roster"):
                    assert shot[field] == direct[field]
                # Commit both forecasts without reading the first route or subsequent exits.
                left = resolve(data, shot, (0, 2))
                right = resolve(data, shot, (1, 5))
                assert left == right == (opening if mode == "catch" else SINGLE[switch][opening])
                predicted = EXITS[left]
                panels, exits = FLIGHT["check_shot"](data, key, shot)
                assert exits == tuple((int(i),) for i in predicted)
                for survey, table in zip(panels, (FIRST, SHIFTED), strict=True):
                    assert tuple(survey.index((j,))+1 for j in CATCHERS) == tuple(map(int, table[left]))
                if left in (6, 7):
                    # On the original menu these two wrong labels pass BOTH readers.
                    for panel in (0, 1):
                        assert LAB["detect"](
                            {**data, "roster": shot["roster"]}, shot["final"], panel
                        ) == [{6: 0, 7: 3}[left]]
                if mode == switch:
                    assert shot["flight"] != direct["flight"]
                    assert all(shot[k] == direct[k] for k in ("final", "shifted", "extra"))
    print("120 optical tests. Both new panels predict every later pair of exits.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
