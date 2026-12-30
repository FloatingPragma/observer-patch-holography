"""Verify the working cuts and every matched payment in the rotated comparisons."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
study = p["p"]
r = study["prior"]["r"]
past = r["past"]


def main():
    data = r["load"](HERE / "books.json.gz")
    previous = r["load"](HERE.parents[2] / "parts.json.gz")
    assert len(previous) == 4 and set(data) == previous.keys() | {
        k + "/staged" for k in previous
    }
    for mode, original in previous.items():
        reverse = mode == "opposite"
        start = past["start"](mode, original["launch"])
        cuts = {}
        rows = data[mode]
        grants = p["programs"]
        assert rows.keys() == grants.keys()
        for name, (paid, survey, probe) in rows.items():
            final, n, loss = past["replay"](start, grants[name], paid, reverse)
            past["replay"](final, dict.fromkeys(study["panel"], 2), survey, reverse, 2)
            past["replay"](final, {past["X"]: 1}, probe, reverse)
            cuts[name] = (final, n, loss)
        for first, second in [("first/0", "first/3"), ("B/early", "U/early")]:
            a, n, loss = cuts[first]
            b, m, other = cuts[second]
            assert a == b and loss == other and n == m + Counter({p["C"]: 3})
            assert rows[first][1:] == rows[second][1:]
        for wrong in ("aligned", "duplicate"):
            assert cuts[wrong + "/B"][0] != cuts[wrong + "/U"][0]
            assert rows[wrong + "/B"][1] != rows[wrong + "/U"][1]
            assert rows[wrong + "/B"][2] == rows[wrong + "/U"][2]
        staged = data[mode + "/staged"]
        assert staged.keys() == p["early"].keys()
        for key, (early, (common, survey, probe)) in staged.items():
            assert early == rows[key + "/early"][0]
            initial = cuts[key + "/early"][0]
            end, _, _ = past["replay"](initial, p["common"], common, reverse)
            past["replay"](end, dict.fromkeys(study["panel"], 2), survey, reverse, 2)
            past["replay"](end, {past["X"]: 1}, probe, reverse)
            assert end[:2] == cuts["first/0"][0][:2]
        a, b = (staged[k][0] for k in ("B", "U"))
        support = {int(v) for v in a.keys() | b.keys() if a.get(v) != b.get(v)}
        assert support == set(p["doors"]) | {p["C"]}
        assert staged["B"][1] == staged["U"][1]
        print(
            mode,
            "pooled and staged comparisons passed",
            cuts["first/0"][1].total(),
            cuts["first/3"][1].total(),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
