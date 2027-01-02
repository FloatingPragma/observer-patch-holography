"""Admit the same grant just after B's next issue. See PAID_RETURN.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = 4720
DIGEST = "23ce14b74cc9c5ff4a363507c564e89a0c256e054d101edce671b0a116146941"


def read(word, slots, j, question):
    positions = [i for i, k in enumerate(word) if k % 8 >= 3]
    payers = [slots[word[i] % 8 - 3] for i in positions]
    payer = payers[question - 1]
    if j == 4:
        assert payer in (4505, 4941)
        return payer, payer == 4941
    # Refine the fourth-payer answer using the issue gap, available
    # by that same receipt even if the grant timing is unknown.
    consecutive = positions[3] == positions[2] + 1
    return payer, payer == 4505 or (payers[0] == 4505 and consecutive)


def check():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    prior = run_path(str(HERE / "paid_return.py"))
    nested = prior["N"]
    sink, links, hand, book = nested["read"]()
    paths = prior["R"]["selection"](links, hand, book, sink)
    matched = nested["filtered"](paths)
    assert len(paths) == 43 and len(matched) == 28
    yes = {
        h for h, p in paths.items() if 3502 in p or 5162 in nested["pay"](p, 4937)[:2]
    }
    assert len(yes) == 16
    original = decompress((HERE / "relay_pair.json.gz").read_bytes())
    paid = decompress((HERE / "paid_return.json.gz").read_bytes())
    assert sha256(original).hexdigest() == prior["R"]["DIGEST"]
    assert sha256(paid).hexdigest() == prior["DIGEST"]
    joint = {732: 8192, 2124: 8192}
    records = []
    for rev, ((flag, trials), unpaid) in enumerate(
        zip(json.loads(paid), json.loads(original), strict=True)
    ):
        assert rev == flag
        slots = sorted(links[B], reverse=flag)
        before = {
            h: bytes.fromhex(next(w for u, w, _ in data if u == B))
            for h, data in unpaid
        }
        now = {
            (h, j, n): (cut, {u: bytes.fromhex(w) for u, w in suffix})
            for h, j, n, cut, suffix in trials
        }
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=flag)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in (False, True):
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and list(base.sent[u]) == book[u][:3]
                and base.credit[u] == sum(book[u][3:])
                for u in links
            )
            size = base.credit + base.debit
            assert base.credit[B] == 329
            for j, panel, question in ((2, paths, 4), (4, matched, 5)):
                counts = Counter()
                changed = {}
                pair = {}
                changed_books = []
                errors = []
                for h in sorted(panel):
                    first = slots[before[h][0] % 8 - 3]
                    assert first in (4505, 4509)
                    n = 2 if j == 2 and first == 4505 else 1
                    initial, reference = now[h, j, n]
                    assert initial == 2 * j - 1
                    lab = reserve(base, [h] + [B] * n)
                    advance_reserved(lab, [h], limit=0, reverse=back)
                    while lab.credit[B] < base.credit[B] + j:
                        assert not lab.settled
                        advance_reserved(lab, limit=1, reverse=back)
                    trigger = lab.words(B)[size[B] :].tobytes()
                    assert trigger == reference[B][:initial] == before[h][:initial]
                    assert len(trigger) == initial and trigger[-1] % 8 >= 3
                    # The unassisted issue is a real posting. No further receipt
                    # may arrive before the intervention.
                    advance_reserved(lab, limit=1, reverse=back)
                    cut = initial + 1
                    prefix = lab.words(B)[size[B] :].tobytes()
                    assert prefix == before[h][:cut] == reference[B][:cut]
                    assert len(prefix) == cut and prefix[-1] % 8 < 3
                    assert lab.credit[B] == base.credit[B] + j and lab.stock[B] == 1
                    advance_reserved(lab, [B] * n, reverse=back)
                    assert lab.settled and not lab.remaining
                    assert lab.funding_log[B, int(size[B]) + cut] == (n,)
                    end = lab.credit + lab.debit
                    suffix = {
                        int(u): lab.words(int(u))[size[u] :].tobytes()
                        for u in np.flatnonzero((end > size) & op.active)
                    }
                    assert suffix.keys() == reference.keys()
                    for u, w in suffix.items():
                        assert Counter(w) == Counter(reference[u])
                        assert [k for k in w if k % 8 < 3] == [
                            k for k in reference[u] if k % 8 < 3
                        ]
                    old, new = reference[B], suffix[B]
                    a, early = read(old, slots, j, question)
                    b, late = read(new, slots, j, question)
                    if j == 2 and first == 4505:
                        pair[h] = new
                    target = (
                        h in yes if j == 2 else nested["order"](paths[h]) == nested["X"]
                    )
                    hit = 4505 if j == 2 else 4941
                    assert (a == hit) == target == early == late
                    if (b == hit) != target:
                        errors.append(h)
                    if a != b:
                        changed[h] = (a, b)
                    if old != new:
                        changed_books.append(h)
                    counts[a, b] += 1
                    records.append([flag, back, h, j, n, cut, a, b, target, new.hex()])
                if j == 2:
                    assert len(changed_books) == 7 and pair.keys() == {4505, 4716}
                    assert errors == ([] if flag else [4716])
                    if flag:
                        assert changed == {4298: (4941, 4509), 4513: (4941, 4509)}
                    else:
                        assert changed == {4716: (4505, 4941), 4947: (4941, 4509)}
                        u, v = pair[4505], pair[4716]
                        assert [k for k in u if k % 8 >= 3] == [
                            k for k in v if k % 8 >= 3
                        ]
                        assert u[:7] == v[:7] and u[7] % 8 < 3 <= v[7] % 8
                else:
                    assert counts == {(4505, 4505): 23, (4941, 4941): 5}
                    assert not changed and not errors and len(changed_books) == 1
                print(
                    flag,
                    back,
                    j,
                    "payer transitions",
                    counts,
                    "changed",
                    changed,
                    "errors",
                    errors,
                    "B books",
                    changed_books,
                    flush=True,
                )
    digest = sha256(
        json.dumps(records, separators=(",", ":")).encode("ascii")
    ).hexdigest()
    assert len(records) == 284 and digest == DIGEST
    print(len(records), digest)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
