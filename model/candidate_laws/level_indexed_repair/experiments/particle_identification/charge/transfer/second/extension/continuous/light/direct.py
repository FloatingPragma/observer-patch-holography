"""Replace the long approach by its final payment and vary Y's initial door."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
trial = run_path(str(HERE / "acquire.py"))
Y, IN, P = trial["Y"], trial["IN"], trial["P"]
trios = run_path(str(HERE / "triples.py"))["main"]()
sender = 32676868


def run(width):
    target, ids, _ = trial["lab"]["apparatus"](width, 0, Y)
    roster = {}
    rows = []
    for key in trios:
        for side in range(3):
            h = target.hand.copy()
            stock = target.stock.copy()
            stock[ids[sender]] = 1
            h[ids[sender]] = P.chart(sender).index(Y)
            for u, k in key:
                h[ids[u]] = k
            h[ids[Y]] = side
            cold = P.Settlement(replace(target.a, stock=stock, hand=h)).advance()
            panel = trial["prices"](
                cold, ids, [Y, sender, *(u for u, _ in key)], roster, through_cost=True
            )
            trials = []
            for source in trial["SOURCES"]:
                catch, a = trial["payment"](cold, ids, source)
                _, b = trial["payment"](catch, ids, sender)
                trials.append([a, b])
            rows.append([panel, trials])
    return dict(roster=roster, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "direct.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("162 local probes match both widths.")
