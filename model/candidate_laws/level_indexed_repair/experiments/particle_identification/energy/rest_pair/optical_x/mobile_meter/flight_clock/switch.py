"""Change one paid door before releasing either trigger."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "trigger.py"))
A = F["A"]
R, X, GUIDE, CLOCK = (A[k] for k in ("R", "X", "GUIDE", "CLOCK"))
JUNCTION = 32670748
EXTRA = (32670742, 32670741, 32670746, 32670751, 32670744, 32670723, 32670726)
STATIONS = A["ROSTER"] | set(EXTRA)
SPACE = STATIONS | {v for u in STATIONS for v in R["PEERS"](u)}


def collect(width, sense):
    parent, ref = A["source"](width, sense)
    first, _ = A["commission"](parent, 12)
    panel = A["copy_bank"](first, SPACE)
    before = panel.b.credit + panel.b.debit
    setup = []
    for u, v in zip(EXTRA, EXTRA[1:]):
        panel.face(u, v, setup)
    for u in (GUIDE[1], CLOCK[1]):
        panel.face(u, X, setup)
    chart = {}
    for u in sorted(STATIONS):
        chart[str(u)] = [panel.names.get(int(j)) for j in panel.b.near[panel.ids[u]]]
        assert chart[str(u)] == list(R["PEERS"](u))
    ref.update(contacts=chart, common=setup, prefix=panel.pages(before))
    rows = {}
    for i in range(4):
        lab = A["copy_bank"](panel, SPACE)
        start = lab.b.credit + lab.b.debit
        turns = []
        for _ in range(i):
            lab.funds(JUNCTION, 1)
            lab.command([lab.ids[JUNCTION]])
            turns.append(lab.ticket(JUNCTION))
            lab.park(turns[-1][1])
        row = dict(turns=turns, setup=lab.pages(start), opening=lab.price_state(sorted(STATIONS)))
        for mode in ("plain", "vacant", "tagged"):
            row[mode] = A["experiment"](F["launch"](lab, mode, STATIONS), width == 6)
        row["signed"] = A["assay"](F["launch"](lab, "plain", STATIONS), width == 6)
        rows[str(i)] = row
    ref["trials"] = rows
    return ref


def main():
    data = {}
    for sense in (1, -1):
        for width in (6, 7):
            row = collect(width, sense)
            assert data.setdefault(str(sense), row) == row
            print(sense, width, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "switch.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
