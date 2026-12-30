"""Test the four detector collisions when both six- and seven-grant programs are allowed."""

import gzip
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
d = run_path(str(HERE / "decode.py"))
p = d["p"]
PANEL = d["PANEL"]
EXTRA = (32674326, 33360944, 32674404)
PAIRS = (
    ("0000113", "001113"),
    ("1111111", "001122"),
    ("4444444", "344444"),
    ("000224", "111124"),
)


def acquire(width):
    native = run_path(str(HERE.parents[1] / "acquire.py"))
    menus = p["menus"](6) | p["menus"](7)
    selected = {name: menus[name] for pair in PAIRS for name in pair}

    def inquiry(base, pay):
        first, _ = pay(base, {p["C"]: 1})
        second, books = pay(first, {p["L"]: 1})
        _, survey = pay(second, dict.fromkeys(PANEL + EXTRA, 2), limit=2)
        return [books, survey]

    prepared = native["base"]["acquire"](width, selected, inquiry=inquiry, tail=100)
    return {m: {k: row[1] for k, row in r["rows"].items()} for m, r in prepared.items()}


def check(data):
    load = p["load"]
    six = load(HERE / "six.json.gz")
    fore = load(HERE / "forecast.json.gz")
    sites = run_path(str(HERE / "survey.py"))["sites"]()
    survey = load(HERE / "survey.json.gz")
    for mode, calibration in six.items():
        stops = {k: v[2][-1] for k, v in fore[mode].items()}
        opening = d["reader"]["opening"](survey[mode], sites)
        states = d["post_doors"](calibration, fore[mode], opening)
        for k, (early, (first, probes)) in calibration.items():
            second = probes[str(p["L"])]
            stops[k] = d["reader"]["end"](second, p["L"])
            state = {u: h for u, (_, h) in opening.items()}
            for stage in (early, first, second):
                for home, word in stage.items():
                    u = int(home)
                    out = [j for j in bytes.fromhex(word) if j < 3]
                    if out and u in state:
                        state[u] = (out[-1] + 1) % 3
            states[k] = state
        classes = {}
        for k, state in states.items():
            symbol = stops[k], tuple(state[u] for u in PANEL)
            classes.setdefault(symbol, []).append(k)
        unresolved = {
            tuple(sorted(group))
            for group in classes.values()
            if len({d["tests"]["price"](k) for k in group}) > 1
        }
        assert unresolved == {tuple(sorted(pair)) for pair in PAIRS}
        for pair in PAIRS:
            nine = []
            twelve = []
            for k in pair:
                second, new = data[mode][k]
                assert d["reader"]["end"](second, p["L"]) == stops[k]
                observed = tuple(
                    next(j for j in bytes.fromhex(new[str(u)]) if j < 3)
                    for u in PANEL + EXTRA
                )
                assert observed == tuple(states[k][u] for u in PANEL + EXTRA)
                nine.append((stops[k], observed[: len(PANEL)]))
                twelve.append((stops[k], observed))
            assert nine[0] == nine[1] and twelve[0] != twelve[1]
        print(
            mode,
            len(states),
            "admissible programs and four nine-door collisions resolved.",
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit(
            "Enable assertions. Use --record once or --native to regenerate the archive."
        )
    path = HERE / "mixed.json.gz"
    if sys.argv[1:]:
        data = acquire(2)
        assert data == acquire(3)
        raw = p["compressed"](data)
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as f:
                f.write(raw)
        assert gzip.decompress(raw) == gzip.decompress(path.read_bytes())
    check(p["load"](path))
