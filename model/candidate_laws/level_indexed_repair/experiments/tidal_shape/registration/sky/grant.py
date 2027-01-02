"""A frozen three-clock prediction with a changed grant at observer 3."""

import json
import sys
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dates.py"))
R = run_path(str(HERE.parents[3] / "openRSI/clock/returns/menu.py"))
BASE = R["BASE"]
T = BASE["T"]
DIGEST = "9fb022b29a26493a7ba9f61d7b4c07fc611c19ad215c216729fcf2a4c41f6188"


def cases():
    return product((False, True), (0, 7), (0,), (0,), (-1, 0, 1), ("000",))


def orders(s, a, c, offset, bits):
    plan = T["plan"](s, a, c, 2, bits)
    date, amount = plan[3][0]
    assert amount == 1
    plan[3][0] = (date + offset, amount)
    return plan


def stop(s, offset, i):
    return T["target"](s, 2, i)


def compare(row):
    books = BASE["decode"](row)
    eight = books[8]
    first, last = D["marks"](eight)
    sent, received = D["contact"](eight, 21)
    pay, get = D["contact"](books[21], 8)
    dates = D["local"](first, received, last[-1], 1, 2)
    assert all(8 <= dates[n + 1] - dates[n] <= 44 for n in range(1, len(dates)))
    # Verify all four directions by occurrence, using the actual number
    # of receipts at 19 before each issue to 8.
    prior = 0
    issues = []
    for event in books[19]:
        if event == -8:
            issues.append(prior)
        if event > 0:
            assert event == 8
            prior += 1
    receipts = [i for i, v in enumerate((x for x in eight if x > 0), 1) if v == 19]
    assert len(issues) == 200 and prior == len(last)
    assert all(60 * k + 1 <= dates[n] for n, k in zip(receipts, issues, strict=True))
    assert all(dates[n] + 1 <= 60 * k for k, n in enumerate(last, 1))
    assert all(dates[n] + 1 <= 40 * j - 38 for n, j in zip(sent, get, strict=True))
    assert all(40 * j - 38 + 1 <= dates[n] for n, j in zip(received, pay, strict=True))
    return dates


def check(native=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    raw = decompress((HERE / "grant.jsonl.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = [json.loads(line) for line in raw.splitlines()]
    assert [tuple(r[:6]) for r in rows] == list(cases())
    if native:
        replay = T["acquire"](jobs=cases(), orders=orders, stop_at=stop)
        assert list(replay) == rows
    # Establish novelty relative to the exact signed input of the reader.
    t, c, u = [BASE[k] for k in "TCU"]
    original = t["records"]()
    controls = {tuple(r[:6]): r[6:8] for r in original}
    prior = {
        BASE["decode"](r)[8]
        for panel in (
            original,
            c["records"](),
            u["records"](t),
            R["PANEL"]["records"](),
        )
        for r in panel
    }
    assert all(compare(r) for r in rows)
    for i in range(0, len(rows), 3):
        early, base, late = rows[i : i + 3]
        p, s, a, c, _, bits = base[:6]
        assert base[6:8] == controls[p, s, a, c, 2, bits]
        assert early[6:8] == base[6:8]
        assert [
            entry[1] for row in (base, late) for entry in row[6] if entry[0] == 3
        ] == [58 + 6 * s, 61 + 6 * s]
        different = {
            site for site, v, w in zip(T["U"], base[7], late[7], strict=True) if v != w
        }
        assert different == {3, 8, 10}
        assert BASE["decode"](late)[8] not in prior
        x, y = compare(base), compare(late)
        assert x.keys() == y.keys()
        changes = [(n - 6 * s, y[n] - x[n]) for n in x if x[n] != y[n]]
        assert changes == ([(64, 2)] if p else [(62, 28), (63, 42), (64, 8)])
    print("12 settings pass, 4 changed books at 8, unchanged endpoints 19 and 21")


if __name__ == "__main__":
    # Keep the flag local. The comparison readers use it to repeat
    # their own 992 preparations, outside the twelve trials here.
    native = "--native" in sys.argv
    if native:
        sys.argv.remove("--native")
    check(native)
