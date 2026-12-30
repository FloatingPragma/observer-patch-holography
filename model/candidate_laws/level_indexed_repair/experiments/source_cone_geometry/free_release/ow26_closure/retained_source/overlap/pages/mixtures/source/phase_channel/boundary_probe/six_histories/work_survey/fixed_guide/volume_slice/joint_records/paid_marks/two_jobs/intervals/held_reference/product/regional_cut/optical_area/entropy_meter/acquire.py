"""Continue W's two mounted drivers and run the actual writers and acknowledger."""

from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[3]
LAB = run_path(str(BASE / "acquire.py"))


def later_windows():
    driver = LAB["DRIVER"]
    load = LAB["load"]
    old = load(BASE / "books.json.gz")
    six = load(LAB["SIX"] / "books.json.gz")["5"]
    first = load(driver["SOURCE"] / "books.json.gz")["5"]
    _, _, _, opening = driver["READ"]["source_books"]()
    w, peer = old["w"], old["peer"]
    windows = {}

    def follow(arm, initial, receiver, interior, loc, give, words, pages):
        if arm != "00":
            return
        assert receiver == w
        for mode in ("ordinary", "early"):
            if mode == "early":
                bank = give(initial, [peer])
                assert words(bank, initial) == first["pilot"]["early"]
                history = list(first["early"])
            else:
                bank = initial
                history = [book for _, book in opening["5"]["flights"][arm]["shots"]]
                history.extend(first["later"])
            for source, ranges in (
                (six, ("49-72", "73-96")),
                (old, ("97-120", "121-144")),
            ):
                for period in ranges:
                    history.extend(source["windows"][f"{mode} {period}"]["driver"])
            assert len(history) == 144
            for book in history:
                after = give(bank, [w])
                assert words(after, bank) == book
                bank = after
            for label in ("145-168", "169-192"):
                start = [int(bank.credit[loc(h)]) for h in (w, peer)]
                frames = []
                for _ in range(24):
                    after = give(bank, [w])
                    frames.append(words(after, bank))
                    bank = after
                windows[f"{mode} {label}"] = {
                    "start": start,
                    "end": [int(bank.credit[loc(h)]) for h in (w, peer)],
                    "driver": frames,
                }

    mounted = driver["BASE"]["LAB"]["capture"](5, modes=("both",), on_launch=follow)
    return windows, old["roster"] | mounted["roster"], w, peer


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --record only to create a missing archive."
        )
    capture = LAB["capture"]
    with patch.dict(capture.__globals__, {"extend": later_windows}):
        captured = capture()
    raw = json.dumps(captured, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        sum(4 * len(v["shots"]) for v in captured["windows"].values()),
        "native specimens",
    )


if __name__ == "__main__":
    main()
