"""Discharge the entire grant, retaining observer totals and signed book digests."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "acquire.py"))
LAB = B["LAB"]


def whole(lab, x, reverse, extra=False):
    grant = dict.fromkeys((0, 10, 12, 14, 16, 17, 22, 24, x), 2199)
    if extra:
        grant[31] *= 2
    bank = LAB["reserve"](lab, grant)
    LAB["advance_reserved"](bank, grant, reverse=reverse)
    assert bank.settled and not bank.remaining and all(bank.stock[:38] == 1)
    assert bank.stock[bank.a.sink] - lab.stock[lab.a.sink] == sum(grant.values())
    books = B["A"]["since"](bank, B["A"]["cut"](lab))
    totals = [int(v) for v in (bank.debit - lab.debit)[:38]]
    assert all(
        totals[u] == int(bank.credit[u] - lab.credit[u]) + grant.get(u, 0)
        for u in range(38)
    )
    digest = sha256(
        json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()
    return [x, grant[x], totals, digest], books


def check():
    rows = []
    for flip in (False, True):
        lab = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for x in (15, 35, 28, 31):
            r, pages = whole(lab, x, False)
            assert (r, pages) == whole(lab, x, True)
            _, _, t, d = r
            print(flip, x, t[11], t[18], Q(t[11], t[18]), d[:10], flush=True)
            panel.append(r)
        double, full = whole(lab, 31, False, True)
        assert (double, full) == whole(lab, 31, True, True)
        first = B["trial"](lab, 31, False)
        assert all(
            pages[u].startswith(first[u]) and full[u].startswith(first[u])
            for u in first
        )
        assert double[2][11] != t[11] and double[2][18] != t[18]
        print("Double 31", double[2][11], double[2][18])
        panel.append(double)
        rows.append(panel)
    assert [a[:3] for a in rows[0]] == [a[:3] for a in rows[1]]
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent file.")
    raw = json.dumps(check(), indent=1) + "\n"
    path = HERE / "totals.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            out.write(raw)
    assert path.read_text() == raw
