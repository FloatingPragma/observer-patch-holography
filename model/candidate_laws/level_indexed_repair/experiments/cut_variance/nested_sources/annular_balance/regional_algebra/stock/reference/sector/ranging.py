"""Compare the earlier nine-marker survey on the three isolated source settings."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[1]
SURVEY = STOCK / "parity/ranging"


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions to verify this comparison.")
    reference = run_path(str(STOCK / "parity/fresh/read.py"))
    cut = STOCK.parents[3]
    geo = reference["load"](cut / "books-202-1500.json.gz")
    sites = {int(h): row for h, row in geo["sites"].items()}
    rims = list(run_path(str(cut / "shared/measure.py"))["rims"](sites, geo["sink"]))
    assert [next(k for k, rim in enumerate(rims) if h in rim[0]) for h in (9, 6, 4)] == [3, 4, 6]
    native = reference["load"](SURVEY / "books.json.gz")
    decoded = reference["load"](SURVEY / "readings.json.gz")["windows"]
    original = reference["load"](STOCK / "parity/fresh/books.json.gz")["1525"]["arms"]
    single, left, right = "1/3", "2/3", "4/3"
    assert len({original[k]["source"]["0"] for k in (single, left, right)}) == 1
    assert native[single]["starts"]["0"] == native[left]["starts"]["0"] == native[right]["starts"]["0"]
    for key, shot in native[single]["cases"].items():
        assert shot["words"]["0"] == native[left]["cases"][key]["words"]["0"]
        assert decoded[single][key] == decoded[left][key]
    assert len(native[single]["cases"]) == 27
    # Same cut-3 class, but an outward shot beyond it can distinguish the arms.
    differing = [
        key for key, shot in native[left]["cases"].items()
        if shot["words"]["0"] != native[right]["cases"][key]["words"]["0"]
    ]
    assert differing == ["0/5/paced"]
    assert [decoded[k]["0/5/paced"]["span"] for k in (left, right)] == [19, 17]
    assert decoded[left]["0/5/fast"]["span"] == decoded[right]["0/5/fast"]["span"]
    print("All 27 complete local ranging windows tie on the nonzero source transfer. "
          "The paced depth-5 control spans 19 and 17 receipt ticks.")


if __name__ == "__main__":
    main()
