"""Reserve two consecutive commands, using one continuous 14-credit clock."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIX = run_path(str(HERE / "acquire.py"))
BEGIN = FIX["BEGIN"]
SITES = "NWPZ"
WORDS = tuple(a + b for a, b in product(SITES, repeat=2))


def tour():
    """An edge from (start, current command) chooses the next command."""
    choices = {
        s: list(reversed(WORDS))
        for s in product((x for x in FIX["TEST"]["STATES"] if FIX["readied"](x)), WORDS)
    }
    todo = [(BEGIN, "NN")]
    path = []
    while todo:
        s, w = todo[-1]
        if choices[s, w]:
            t = FIX["apply"](s, w + w[1])
            t = FIX["apply"](t, FIX["correction"](t))
            todo.append((t, choices[s, w].pop()))
        else:
            path.append(todo.pop())
    assert len(path) == 2305 and path[0] == path[-1] == (BEGIN, "NN")
    assert not any(choices.values())
    return [w for _, w in reversed(path)]


def pack(pairs):
    _, code, _ = FIX["TEST"]["local_reader"]()
    prior = FIX["TEST"]["LAB"]["read"]("books.json.gz")
    data = {"pairs": pairs}
    for width, sense in ((5, 1), (6, -1)):
        label = f"{width}/{sense}"
        result = FIX["drive"](width, sense, prior[label], pairs, code)
        tickets = result.pop("tickets")
        print(label, len(tickets), "tickets", flush=True)
        result["payments"] = sha256(
            json.dumps(tickets, separators=(",", ":")).encode()
        ).hexdigest()
        data[label] = result
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    path = HERE / "later.json.gz"
    raw = pack(tour())
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
