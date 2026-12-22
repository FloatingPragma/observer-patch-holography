"""Reopen the same 128 histories for an independent record of bills and releases."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

from . import launch
from .read import GRAPH

ARCHIVE = Path(__file__).with_suffix(".json.gz")
EDGES = Path(__file__).with_name("edges.json")


def one(n):
    events = []
    labels = [0] * 30

    def observe(op, homes, record, answers):
        a, b = record["before"], record["after"]
        keys = GRAPH.face_edges[op.index] if op.kind == "face" else [op.index]
        for k, prior, value in zip(keys, a["electric"], b["electric"], strict=True):
            assert labels[k] == prior
            labels[k] = value
        row = [
            launch.KINDS.index(op.kind),
            int(op.index),
            sum(
                int(x["answer"] == "ready") << i
                for i, x in enumerate(answers[: len(homes)])
            ),
        ]
        if record["outcome"] == "odd" and a["load"] != b["load"]:
            source = 0 if a["load"][0] != 1 else 1
            t = a["load"][source] - 1
            debit = sum(a["reserve2"]) - sum(b["reserve2"])
            assert debit % 2 == 0
            row.extend([t, source, debit // 2])
        elif record["outcome"] == "strict":
            row.append(0)
        elif record["outcome"] == "released":
            credit = sum(b["reserve2"]) - sum(a["reserve2"])
            assert credit > 0 and credit % 2 == 0
            row.extend([int(op.choice), credit // 2])
        events.append(row)

    copy = launch.one(n, observe)
    return copy, events, labels


def generate():
    with ProcessPoolExecutor(max_workers=2) as pool:
        records, events, labels = zip(*pool.map(one, range(launch.N)), strict=True)
    assert json.loads(gzip.decompress(launch.ARCHIVE.read_bytes())) == list(records)
    return json.dumps(events, separators=(",", ":")).encode(), "[\n" + ",\n".join(
        map(json.dumps, labels)
    ) + "\n]\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    data, labels = generate()
    if sys.argv[1:] == ["--write"] and not ARCHIVE.exists():
        ARCHIVE.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == data
    if sys.argv[1:] == ["--write"] and not EDGES.exists():
        EDGES.write_text(labels)
    assert EDGES.read_text() == labels
    print(sha256(data).hexdigest())
