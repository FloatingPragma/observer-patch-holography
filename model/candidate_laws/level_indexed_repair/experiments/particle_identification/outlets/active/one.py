"""Use only the calibrated predecessor's receipts and its final two-grant report."""

from collections import Counter
from pathlib import Path
from hashlib import sha256
import argparse
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import DATA, full, reserve, advance_reserved, probe

PREDECESSORS = {32: 25, 33: 24, 34: 23, 35: 22, 36: 31, 37: 30, 272: 1801}


def flag(h, incoming):
    """P hears one of the first two payments unless the first one collects."""
    assert len(incoming) == len(set(incoming)) and set(incoming) - {h}
    return int(h not in incoming)


def on_clock(h, ops, slot, reply):
    """No hidden book, other observer, or starting copy enters this call."""
    dates = [i for i, b in enumerate(ops) if b >= 3]
    marks = [
        (credit, entry + 1)
        for credit, entry in enumerate(dates, 1)
        if ops[entry] == 3 + slot
    ]
    assert marks
    x = flag(h, reply)
    return dict(
        witness=PREDECESSORS[h],
        markers=len(marks),
        first=marks[0],
        latest=marks[-1],
        closingCredit=len(dates),
        reply=reply,
        issueCredit=len(dates) + len(reply),
        afterFirst=len(marks) - x,
        afterLatest=1 - x,
    )


def score(row, hidden, pred, collector):
    # The previous marker at each chosen start is excluded.
    anchors = [i for i, w in enumerate(hidden) if w == pred]
    assert len(anchors) == row["markers"]
    for key, anchor in (("afterFirst", anchors[0]), ("afterLatest", anchors[-1])):
        assert row[key] == hidden[anchor + 1 :].count(collector)


def archived(acquisition, phase):
    path = DATA / f"phase-{phase}-books.npz"
    assert sha256(path.read_bytes()).hexdigest() == acquisition["digest"]
    with np.load(path, allow_pickle=False) as d:
        start, tape, priority, cuts, near = (
            d[k] for k in ("start", "tape", "priority", "cuts", "near")
        )

    def local(u, cut):
        return (tape[start[u] : start[u] + cuts[cut, u]] % 8).tolist()

    results = {}
    for k in range(113):
        if k == 56:
            continue
        for h in range(32, 38):
            p = PREDECESSORS[h]
            slot = priority[p].tolist().index(h)
            words = local(p, k + 1)
            end = acquisition["cuts"][k + 1][str(h)][1][str(p)]
            row = on_clock(h, words, slot, end)
            begin = acquisition["cuts"][k][str(h)][1][str(p)]
            hits = words[int(cuts[k, p]) :].count(3 + slot)
            row["fixedWindow"] = hits + flag(h, begin) - flag(h, end)
            results[k, h] = row
    # Now expose the covered payments.
    for (k, h), row in results.items():
        payees = near[h].tolist()
        terminal = payees.index(40)
        pred = payees.index(PREDECESSORS[h])
        assert (pred + 1) % 3 == terminal
        hidden = local(h, k + 1)
        score(row, hidden, pred, terminal)
        assert hidden[int(cuts[k, h]) :].count(terminal) == row["fixedWindow"]
    return Counter(row["afterLatest"] for row in results.values())


def single_run():
    # No fork at the opening. The terminal challenge continues the actual
    # bank using the ordinary reserved journal API after the unknown grants.
    mesh = full.prepare(0, seed=1477)
    h, p = 35, 22
    results = []
    for grants in ([33, 34], [33, 34, 35]):
        bank = full.Settlement(mesh).advance()
        bank = reserve(bank, [32, *grants, 35, 35, 13, 13, 13])
        advance_reserved(bank, [32])
        advance_reserved(bank, grants)
        old = int(bank.credit[p] + bank.debit[p])
        stop = int(bank.credit[h] + bank.debit[h])
        advance_reserved(bank, [35, 35, 13, 13, 13])
        words = (bank.words(p) % 8).tolist()
        prio = mesh.priority[p].tolist()
        extension = words[old:]
        end = next(i for i, w in enumerate(extension) if w < 3)
        senders = [prio[w - 3] for w in extension[:end]]
        result = on_clock(h, words[:old], prio.index(h), senders)
        score(
            result,
            (bank.words(h)[:stop] % 8).tolist(),
            mesh.near[h].tolist().index(p),
            mesh.near[h].tolist().index(mesh.sink),
        )
        results.append(result)
    assert [x["afterLatest"] for x in results] == [0, 1]
    return results


def batch(probes):
    h, p = 272, 1801
    raw = (HERE.parent / "full/books.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == probes["digest"]
    data = json.loads(gzip.decompress(raw))
    words = data["arms"]["batch"][0]["words"]
    clean = lambda u: [w % 8 for w in bytes.fromhex(words[str(u)])]
    trial = probes["arms"]["batch"][0]
    reply = trial["closing"][str(h)][1][str(p)]
    result = on_clock(h, clean(p), full.priorities(p).index(h), reply)
    result["fixedWindow"] = (
        result["markers"]
        + flag(h, trial["opening"][str(h)][1][str(p)])
        - flag(h, reply)
    )
    score(
        result,
        clean(h),
        full.chart(h).index(p),
        full.chart(h).index(2 * full.COLLECTOR + 1),
    )
    assert result["fixedWindow"] == 10
    return result


def run():
    data = json.loads(gzip.decompress((HERE / "probes.json.gz").read_bytes()))
    final = Counter()
    for phase, archive in enumerate(data["archive"]):
        final.update(archived(archive, phase))
    assert sum(final.values()) == 1344
    return dict(
        archiveChecks=sum(final.values()),
        latestExitHistogram=dict(final),
        continuingControl=single_run(),
        batch=batch(data["sphere"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    out = HERE / "one.json"
    if args.write:
        out.write_text(raw)
    assert out.read_text() == raw
    print(raw)
