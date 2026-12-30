"""Buy the source grant, the free flight, and all triggered one- and four-unit clock trials."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROTOCOL = run_path(str(HERE / "protocol.py"))
RUN = run_path(str(PROTOCOL["PASSAGE"] / "acquire.py"))
LAB = RUN["LAB"]
SHOT = LAB["FLIGHT"]["shot"]
A = LAB["A"]


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes this acquisition once.")
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    roster = {}
    panels = {}
    touched = {5, 9}

    def add_roster(pages):
        for key in pages:
            u = int(key)
            if u not in roster:
                roster[u] = [mesh.near[u].tolist(), mesh.priority[u].tolist()]

    for budget in PROTOCOL["BUDGETS"]:
        opened, source = SHOT(blank, 5, budget)
        reversed_open, reverse_source = SHOT(blank, 5, budget, reverse=True)
        assert reverse_source == source
        touched.update(map(int, source))
        _, baseline = SHOT(opened, 9, 1)
        assert baseline == SHOT(reversed_open, 9, 1, reverse=True)[1]
        add_roster(baseline)
        touched.update(map(int, baseline))
        _, cases = PROTOCOL["cuts"](baseline, roster, int(mesh.sink))
        trials = {}
        for cut, trigger in cases.items():
            for amount in (1, 4):
                record = RUN["acquire"](opened, trigger, reverse=False, amount=amount)
                other = RUN["acquire"](reversed_open, trigger, reverse=True, amount=amount)
                assert record == other
                trials[f"{cut}/{amount}"] = record
                touched.update(map(int, record["books"]))
        panels[str(budget)] = dict(source=source, baseline=baseline, trials=trials)

    panel = PROTOCOL["BASE"]["BASE"]["load_file"](PROTOCOL["BASE"]["FREE"] / "training.json.gz")["202/1477"]
    known = set(map(int, panel["bids"]))
    extra = {}
    for u in sorted(touched - known):
        one = SHOT(blank, u, 1, first=True)[1]
        two = None if one else SHOT(blank, u, 2, first=True)[1]
        extra[str(u)] = [one, two]
        add_roster(one or two)
    add_roster(touched)
    out = dict(sink=int(mesh.sink), roster=roster, bids=extra, panels=panels)
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced eight source purchases and all", sum(len(p["trials"]) for p in panels.values()),
          "locally triggered trials, with both service enumerations.")


if __name__ == "__main__":
    main()
