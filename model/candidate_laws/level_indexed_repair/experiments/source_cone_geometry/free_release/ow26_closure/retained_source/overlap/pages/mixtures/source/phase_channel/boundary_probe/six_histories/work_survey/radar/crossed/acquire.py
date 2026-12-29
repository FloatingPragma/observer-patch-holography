"""Pre-fund the W query and a second ordinary emitter on W's 14th release cut."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
PREP, load = LAB["PREP"], LAB["load"]


def capture():
    width = 3
    old = load(HERE.parent / "books.json.gz")["3"]
    land = old["landmarks"]
    dates = load(LAB["SURVEY"]["PHASE"] / "dates.json.gz")["3"]["tests"]
    results = {}

    def visit(rig, cut, s, x, record):
        if "/".join((s, x)) not in ("01/11", "11/01"):
            return
        name = s + "/" + x
        test = dates[name]["ordinary"]
        bank = rig["give"](cut, [h for h in test["funded"] for _ in range(16)])
        assert record(cut, bank) == test["words"]
        driver = old["rows"][old["settings"][name]]["drivers"][0]
        give, loc = rig["give"], rig["loc"]
        for shot in driver[:13]:
            end = give(bank, [land[0]])
            assert record(bank, end) == shot["query"]["words"]
            bank = end
        start = [int(bank.credit[loc(h)]) for h in land]
        assert start[0] == 22
        arms = {}
        for target in (
            1,
            3,
            4,
        ):  # other two W doors and independent Z, never the receiving B
            h = land[target]
            for n in (1, 3):
                for mode, sites in (
                    ("query", [land[0]]),
                    ("pilot", [h] * n),
                    ("both", [land[0]] + [h] * n),
                ):
                    end = give(bank, sites)
                    assert end.settled and not end.remaining
                    words = record(bank, end)
                    if mode == "query":
                        assert words == driver[13]["query"]["words"]
                    arms[f"{target}/{n}/{mode}"] = dict(
                        words=words, end=[int(end.credit[loc(u)]) for u in land]
                    )
        results[name] = dict(start=start, arms=arms)

    primary = PREP["capture"](width, on_report=visit)
    assert len(results) == 2 and results["01/11"] == results["11/01"]
    return dict(landmarks=land, roster=primary["roster"], row=results["01/11"])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All joint/query-only/pilot-only books reproduced on both date-12 histories.")
