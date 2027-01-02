"""Read the same ordinal contacts after releasing a second unit at each cut."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
PLAN = "4b83a2fcf9413c82e4e8dfd91890fac5d904872e1fe72efe9e72098fa779cb29"
PAIRS = ((8, 23), (38, 3), (8, 21), (38, 21))


def acquire(change=False, stop=8):
    import numpy as np

    a = run_path(str(HERE.parents[1] / "acquire.py"))
    step = a["step"]
    twins = [a["peer_openings"](h, v) for h, v in PAIRS]
    out = {}
    for (mesh, rev, label, b, _), *others in zip(
        a["S"]["sources"](), *twins, strict=True
    ):
        if label == "4,1,1,0,0":
            continue
        copies = [(np.arange(mesh.sink + 1), b)]
        for idx, r, name, t in others:
            assert (rev, label) == (r, name)
            copies.append((idx, t))
        a["compare"](copies)
        start = b.credit + b.debit
        rows = {}
        used = set()
        donors = run_path(str(HERE.parent / "follow.py"))["menu"]()[1]
        for k in [u for u in donors if u != 12] if change else range(-2, 39):
            pause = stop if change else k
            donor = k if change else 12
            grants = [12] if k == -2 else [36] if k == -1 else [36, donor]
            runs = a["fork"](copies, grants)
            lead = runs[0][1]
            cut = {}
            if k < 0:
                a["release"](runs, grants[0], rev)
            else:
                for idx, r in runs:
                    step(r, [int(idx[36])], limit=0)
                    while int(r.debit.sum() - b.debit.sum()) < pause:
                        assert not r.settled
                        step(r, limit=1, reverse=rev)
                a["compare"](runs)
                cut = a["S"]["P"]["suffix"](lead, start)
                for idx, r in runs:
                    step(r, [int(idx[donor])], reverse=rev)
            a["compare"](runs)
            assert all(t.settled and not t.remaining for _, t in runs)
            words = a["S"]["P"]["suffix"](lead, start)
            used.update(map(int, words))
            reports = {}
            for (h, v), (idx, active) in zip(PAIRS, runs[1:], strict=True):
                reports[f"{h}/{v}"] = [
                    [
                        e["latestForeignCredit"]
                        for e in active.journal(int(idx[u]))
                        if e["kind"] == "credit"
                    ][int(b.credit[u]) :]
                    for u in (h, v)
                ]
            assert all(
                lead.funding_log[
                    u, int(start[u]) + (len(cut.get(str(u), "")) // 2 if i else 0)
                ][-1]
                == 1
                for i, u in enumerate(grants)
            )
            rows[str(k)] = [cut, words, reports]
        roster = {
            str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in used
        }
        assert out.setdefault(label, [roster, rows]) == [roster, rows]
        print(label, rev, len(rows), flush=True)
    assert len(out) == 2
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    assert sha256((HERE / "phase_plan.md").read_bytes()).hexdigest() == PLAN
    raw = acquire()
    target = HERE / "phases.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
