"""Present an independent second source word and run the original paid report."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ADAPTIVE = HERE.parent / "survey" / "adaptive" / "acquire.py"
WORDS = ("00", "01", "10", "11")


def capture(width, on_report=None):
    rig = run_path(str(ADAPTIVE))["mount"](width)
    facts, panel = rig["src"], rig["panel"]
    loc, labels, give = rig["loc"], rig["homes"], rig["give"]
    path, w = panel["path"], rig["w"]
    roster = dict(panel["roster"])
    shots = {}

    def record(a, b):
        before, after = a.credit + a.debit, b.credit + b.debit
        words = {}
        for slot in np.flatnonzero(after != before):
            home = str(labels[slot])

            def name(site):
                return labels[site] if 0 <= site < len(labels) else None

            roster[home] = {
                "doors": [name(s) for s in b.a.near[slot]],
                "incoming": [name(s) for s in b.a.priority[slot]],
            }
            words[home] = b.words(slot)[int(before[slot]) :].tobytes().hex()
        return words

    for source in WORDS:
        for message in ("single", *WORDS):
            bank = rig["cuts"]["formation"][source]
            frames = []

            def stage(sites):
                nonlocal bank
                child = give(bank, sites)
                frames.append(record(bank, child))
                bank = child

            if message != "single":
                sites = []
                for bit, hub, payees in zip(
                    message, facts["hubs"], facts["groups"], strict=True
                ):
                    sites.extend(payees if bit == "0" else [hub] * 3)
                stage(sites)
            stage(facts["hubs"])
            stage([h for h in panel["callers"] for _ in range(4)])
            for i in range(len(path) // 2):
                stage([h for h in (path[i], path[-1 - i]) for _ in range(4)])
                if all(bank.page[loc(w), j] for j in (0, 7)):
                    break
            native = []
            for value in bank.page[loc(w)]:
                credit, slot = divmod(int(value), 1 << 32)
                native.append([labels[slot - 1], credit] if slot else None)
            shots[source + "/" + message] = {
                "frames": frames,
                "finalPages": native,
                "finalCredit": int(bank.credit[loc(w)]),
            }
            if on_report is not None and message != "single":
                on_report(rig, bank, source, message, record)
    return {"roster": roster, "shots": shots, "w": w}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = {str(width): capture(width) for width in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced the four single and sixteen double exposures on each collar.")
