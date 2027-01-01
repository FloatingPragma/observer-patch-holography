"""Predict paired credit reports from matching payment records."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "reports.py"))
W, ABC, load = OLD["W"], OLD["ABC"], OLD["load"]
PEERS = (2, *ABC)


def extended():
    data = load(HERE.parent / "sealed.json.gz")
    more = load(HERE / "later.json.gz")
    data["roster"].update(more["roster"])
    for key, case in data["cases"].items():
        case["shots"].extend(more["cases"][key])
    return data


def forecast():
    data = extended()
    panel = load(HERE.parent.parent / "books.json.gz")
    table = {str(u): {} for u in PEERS}
    for key, case in data["cases"].items():
        original = panel["cases"][key]
        words = [(original[t], panel["roster"]) for t in ("formation", "pulse")]
        words.extend((s["books"], data["roster"]) for s in case["shots"])
        for u in PEERS:
            table[str(u)][key] = [
                OLD["project"](words, a, b) for a, b in ((W, u), (u, W))
            ]
    return table


def acquire():
    collect = run_path(str(HERE.parent / "marks.py"))["collect"]
    data = extended()
    # The native monitor requires opposite lanes. Keep 2 in the forecast.
    records = {str(u): collect(14, u, data) for u in ABC}
    for u in ABC:
        assert records[str(u)] == collect(16, u, data)
    return records


def encode(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--repeat"]):
        raise SystemExit("Enable assertions. Use --record once or --repeat to replay.")
    predicted = encode(forecast())
    print(len(predicted), sha256(predicted).hexdigest(), flush=True)
    if sys.argv[1:]:
        actual = encode(acquire())
        ordered = json.loads(predicted)
        del ordered["2"]
        assert actual == encode(ordered)
        path = HERE / "paired.json.gz"
        if sys.argv[1] == "--record" and not path.exists():
            with path.open("xb") as file:
                file.write(compress(actual, mtime=0))
        assert decompress(path.read_bytes()) == actual
        print("Both widths agree with every prediction.")
