"""Choose a held directional reading on a second caller from the frozen blank only."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "locate.py"))


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def station(prep, u):
    evidence = prep["calibration"][str(u)]
    full = bytes.fromhex(evidence["4"][str(u)])
    short = bytes.fromhex(evidence["3"][str(u)])
    assert len(short) in (2, 3) and len(full) == 3
    assert short == full[: len(short)] and set(w % 8 for w in full) == {0, 1, 2}
    roster = prep["rosters"]
    collectors = set(prep["collectors"])
    for words in evidence.values():
        for w in bytes.fromhex(words[str(u)]):
            dest = roster[str(u)]["doors"][w % 8]
            if dest not in collectors:
                (receipt,) = bytes.fromhex(words[str(dest)])
                assert (receipt >> 3) == (w >> 3) and 3 <= receipt % 8 < 6
                assert roster[str(dest)]["incoming"][receipt % 8 - 3] == u
    return len(short) == 3, [roster[str(u)]["doors"][w % 8] for w in full]


def predict():
    original = load("forecast.json.gz")
    survey = load("books.json.gz")
    inside = set(sum(survey["layers"][:-1], []))
    fringe = survey["layers"][-1]
    standards = {int(u): station(original, int(u)) for u in original["calibration"]}
    collector = set(original["collectors"])
    source = survey["homes"]

    def response(caller, arm):
        funded = {h for i, h in enumerate(source) if str(i) in arm}
        return READER["forecast"](
            caller,
            funded,
            inside,
            standards.__getitem__,
            collector.__contains__,
            64,
            gross=True,
        )

    choices = []
    for u in fringe:
        if u == original["selected"][0][0]:
            continue
        a, b = response(u, "01"), response(u, "02")
        for i, (x, y) in enumerate(zip(a, b, strict=True), 1):
            if x != y:
                choices.append((i, u))
                break
    if not choices:
        return dict(selected=[], forecasts={})
    count, u = min(choices)
    forecasts = {k: response(u, k)[:count] for k in original["codes"][str(u)]}
    return dict(selected=[[u, count]], forecasts=forecasts)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("stage", choices=("forecast", "observe"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    api = run_path(str(HERE / "address.py"))
    if args.stage == "forecast":
        result = predict()
        api["archive"]("crossing-forecast.json.gz", result, args.record)
        print(
            "Selected",
            result["selected"],
            "held counts",
            {k: v[-1] for k, v in result["forecasts"].items()},
        )
    else:
        selected = load("crossing-forecast.json.gz")["selected"]
        result = api["measure"](14, selected)
        assert result == api["measure"](18, selected)
        api["archive"]("crossing.json.gz", result, args.record)
        print("Reproduced the held second-caller records on both collars.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
