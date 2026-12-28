"""Reacquire both indistinguishable source preparations on the public native kernel."""

from hashlib import sha256
from pathlib import Path
import sys
import numpy as np

CANDIDATE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CANDIDATE))
from engine import Settlement, prepare  # noqa: E402 - use this checkout in isolated Python
from continuation import advance_reserved, reserve  # noqa: E402


def recheck(rival):
    opening = prepare(0, seed=1477)
    cold = Settlement(opening).advance()
    parent = reserve(cold, [32])
    advance_reserved(parent, [32])
    hidden = rival["hidden"]
    scans = []
    banks = []
    for budget in (rival["visibleGrants"], [*rival["visibleGrants"], hidden]):
        z = reserve(parent, budget)
        advance_reserved(z, budget)
        banks.append(z)
        exits = []
        for u in range(32, 38):
            start = z.start[u]
            old = parent.credit[u] + parent.debit[u]
            words = z.tape[start : start + z.credit[u] + z.debit[u]] & 7
            outlet = z.near[u].tolist().index(z.a.sink)
            for i in np.flatnonzero(words[old:] == outlet) + old:
                exits.append(
                    dict(
                        issuer=u,
                        side=outlet,
                        entry=int(i) + 1,
                        credit=int(np.count_nonzero(words[: i + 1] >= 3)),
                    )
                )
        scans.append(exits)
    left, right = banks
    assert scans == rival["terminalOriginals"]
    visible = [u for u in range(38) if u != hidden]
    for key in ("stock", "hand", "sent", "credit", "debit", "mask", "page", "known"):
        assert np.array_equal(getattr(left, key)[visible], getattr(right, key)[visible])
    for key in ("offer", "ack", "direct", "first"):
        assert np.array_equal(getattr(left, key), getattr(right, key))
    for i, u in enumerate((0, opening.bea)):
        assert np.array_equal(
            left.front[i, : left.credit[u]], right.front[i, : right.credit[u]]
        )
    evidence = []
    for u in visible:
        pages = [
            z.tape[z.start[u] : z.start[u] + z.credit[u] + z.debit[u]].tobytes()
            for z in banks
        ]
        assert pages[0] == pages[1]
        evidence.append(
            [u, len(pages[0]), int(left.credit[u]), sha256(pages[0]).hexdigest()]
        )
    assert evidence == rival["identicalWorkingBooks"]
    working = int((left.debit - parent.debit)[:38].sum()) - len(scans[0])
    assert working == rival["workingContacts"]
    return dict(
        covered=hidden,
        counts=list(map(len, scans)),
        unmaskedObservers=len(evidence),
        workingPayments=working,
        addedExit=scans[1][-1],
    )
