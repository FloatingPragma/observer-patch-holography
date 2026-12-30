"""Freeze the local streams predicted by earlier independent single payments."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
REC = HERE.parents[1]
R = run_path(str(REC / "read.py"))
PROGRAMS = {
    "centre": (0, (0,) * 5),
    "leaf": (7, (7,) * 18),
    "sibling": (7, (7,) * 11 + (33,) + (7,) * 15),
}
MARK = 6


def canonical(panel, u, raw):
    # Paying doors keep the local number. Incoming doors keep their peer;
    # at 0 translate that peer to its physical port, at each leaf to port 0.
    peers = panel["doors"][str(0)] if u == 0 else [0]
    return bytes(
        x if x < 3 else 3 + peers.index(panel["incoming"][str(u)][x - 3]) for x in raw
    )


def code(panel, records, moves, s, reader, program):
    out = bytearray()
    for donor in program:
        shot = records["".join(map(str, s))][panel["sites"].index(donor)]["payment"]
        if donor == reader:
            out.append(MARK)
        out.extend(canonical(panel, reader, bytes.fromhex(shot["words"][str(reader)])))
        s = moves[s][donor]
    return bytes(out)


def registered():
    key = "1477/0"
    panel = R["load"](REC.parents[2] / "books.json.gz")[key]
    records = R["load"](REC / "books.json.gz")[key]
    moves, _ = R["transitions"](panel, records)
    ss, _ = R["partition"](panel, moves)
    tables = {
        name: {
            "".join(map(str, s)): code(panel, records, moves, s, reader, program).hex()
            for s in sorted(ss)
        }
        for name, (reader, program) in PROGRAMS.items()
    }
    assert [len(set(tables[n].values())) for n in PROGRAMS] == [54, 36, 54]
    return tables


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record freezes a new file.")
    path = HERE / "forecast.json"
    raw = json.dumps(registered(), sort_keys=True, indent=2) + "\n"
    if sys.argv[1:]:
        with path.open("x", encoding="utf-8") as f:
            f.write(raw)
    assert path.read_text() == raw
    print("Three continuing protocols, 54 opening records each, verified.")
