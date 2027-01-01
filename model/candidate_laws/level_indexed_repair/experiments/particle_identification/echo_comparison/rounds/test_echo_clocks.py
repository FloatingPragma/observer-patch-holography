"""Check both complete-sphere comparisons without running the native service."""
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def test_echo_orders():
    api = run_path(str(HERE / "affine" / "read.py"))
    for seed in api["CASES"]:
        api["audit"](seed)


def test_separate_counters():
    run_path(str(HERE / "prompt" / "read.py"))["audit"]()


def test_mask_final_tickets():
    """Repeat each prediction without its two arrival positions."""
    api = run_path(str(HERE / "prompt" / "read.py"))
    runs = json.loads(decompress((HERE / "prompt" / "962053.json.gz").read_bytes()))
    w = api["W"]
    books = api["Books"](runs[0]["words"])
    for v in api["PARTNERS"]:
        targets = list(books.calls(v))
        # Remove every arrival from V, even the ones before the call.
        saved = books.received.pop((v, w))
        for i, depth, j, y, k in targets:
            # Remove the last pilot arrival and everything after it.
            arrivals = books.received[y, w]
            books.received[y, w] = arrivals[:k]
            assert (i, depth, j, y, k) in books.calls(v, launch=i)
            books.received[y, w] = arrivals
        books.received[v, w] = saved
