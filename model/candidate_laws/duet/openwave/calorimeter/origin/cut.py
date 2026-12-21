"""Equal prices and every labelled contrast. A changed source still matters."""

import gzip
from hashlib import sha256
import json
import numpy as np

from .audit import DIV, FACE, HERE, HOMES, P, W, flow, potentials, release, save
from .launch import SEED, observer, one, score
from .scalar import VISIBLE, panel, measures

ARCHIVE = HERE / "cut.json.gz"
CUT = ((5, 1), (19, 9), (10, 11), (14, 13), (15, 6))


def collect():
    assert set(sum(CUT, ())).intersection(P + W) == {1}
    assert len(set(sum(CUT, ()))) == 10
    side = np.array([int(i in HOMES[9]) for i in range(20)])
    hidden = sum(flow(edge) for edge in CUT)
    assert np.array_equal(hidden, -DIV.T @ side)
    assert not set(np.flatnonzero(hidden)) & VISIBLE
    assert not (hidden @ FACE).any()

    books = {str(s): one(s, s, 11, CUT) for s in (-1, 1)}
    raw = json.dumps(books, separators=(",", ":"), default=lambda x: x.item()).encode()
    if ARCHIVE.exists():
        assert raw == gzip.decompress(ARCHIVE.read_bytes())
    else:
        ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
    previous = {}
    arms = {}
    panels = []
    seen = {}
    for k, rows in json.loads(raw).items():
        s = int(k)
        report = panel(rows, cancelled=6)
        panels.append(report)
        before = flow(W) + s * hidden
        after = release(before + flow(P), 0)
        for label, e in (("before", before), ("after", after)):
            f = e @ FACE
            assert report[label]["f"] == f.tolist()
            assert report[label]["measures"] == measures(int(e @ e), f)
        for i in range(20):
            tape = [
                r for r in observer(rows, i) if r["stage"] not in ("read", "complete")
            ]
            if i in (4, 7):
                assert previous.setdefault(i, tape) == tape
            # Same local questions, ready marks, reserve prices and detector answers.
            projection = [
                (
                    r["kind"],
                    r["index"],
                    r["choice"],
                    r["versions"],
                    r["ticks"],
                    r["answers"],
                    r["before"]["reserve2"],
                    r["after"]["reserve2"],
                    r["outcome"],
                )
                for r in tape
            ]
            assert seen.setdefault(i, projection) == projection
        v = potentials(11, 10)
        targets = [
            str(sum(t * int(q) for t, q in zip(v, DIV @ h))) for h in (before, after)
        ]
        result = score(rows, 11)
        assert result["moved"] == (s == 1)
        arms[k] = dict(read=result, potential_11_10=targets)
    assert panels[0] == panels[1]
    return dict(
        seed=SEED,
        sha256=sha256(raw).hexdigest(),
        matched_questions={k: len(t) for k, t in previous.items()},
        common=panels[0],
        arms=arms,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    data = collect()
    save(HERE / "cut.json", data)
    print(data)
