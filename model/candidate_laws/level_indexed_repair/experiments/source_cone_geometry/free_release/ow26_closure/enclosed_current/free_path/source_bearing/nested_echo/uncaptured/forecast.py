"""Predict the first changed numbered door, or continued travel at the old catcher."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RECORD = run_path(str(HERE.parents[1] / "forks.py"))


def load(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def predict(original, roster, sink, trial):
    funded, books = trial
    RECORD["FLIGHT"]["P"]["tickets"](books, roster, sink)
    source = {int(u): n for u, (_, n) in funded.items()}
    issues = Counter()
    credits = Counter()
    for u in set(original):
        words = bytes.fromhex(books.get(str(u), ""))
        issues[u] = sum(op < 3 for op in words)
        credits[u] = len(words) - issues[u]
    for u in set(original[:-1]):
        assert issues[u] == credits[u] + source.get(u, 0)
    target = original[-1]
    occupied = credits[target] + source.get(target, 0) - issues[target]
    assert occupied in (0, 1)
    for j, (u, v) in enumerate(zip(original[:-1], original[1:], strict=True)):
        exits = roster[u][0]
        assert exits.count(v) == 1
        if issues[u] % 3:
            door = (exits.index(v) + issues[u]) % 3
            return ["fork", j, u, door, exits[door]]
    return ["continue" if occupied else "identical", len(original) - 1, target]


def forecasts():
    panel = load("calibration")
    path = RECORD["flights"]()[0]["202/1477", 96, 9, 5]
    roster = {int(u): row for u, row in panel["roster"].items()}
    expected = {f"{u}/{n}": {u: n} for u in set(path[:-1]) for n in (1, 3, 12)}
    expected.update(blank={}, remote={panel["remote"]: 1}, clocks={9: 75, 18: 57}, catcher={329: 1})
    assert panel["trials"].keys() == expected.keys()
    out = {}
    for name, trial in panel["trials"].items():
        assert {int(u): n for u, (_, n) in trial[0].items()} == expected[name]
        out[name] = predict(path, roster, panel["sink"], trial)
        touched = any(str(u) in trial[1] or u in expected[name] for u in path)
        assert (out[name][0] == "identical") == (not touched)
    assert out["catcher"][0] == "continue" and out["blank"] == out["remote"]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    result = forecasts()
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n"
    file = HERE / "forecast.json"
    if sys.argv[1:] == ["--record"]:
        with file.open("x") as stream:
            stream.write(raw)
    elif sys.argv[1:]:
        raise SystemExit("Use --record only at registration.")
    assert file.read_text() == raw
    print(len(result), "forecasts. Clock funding:", result["clocks"], Counter(v[0] for v in result.values()))
