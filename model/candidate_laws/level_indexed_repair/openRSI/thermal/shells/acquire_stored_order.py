"""Vary a single local purchase through a report. See STORED_ORDER_PLAN.md."""

from bz2 import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_pilot_report.py"))
FILE = HERE / "stored_order.json.bz2"
PLAN = "3eaf7c4b4ee69fc2db549d58769cc47c6aad8a598f5b4a819724f071c3acdb04"
U, P = 4230, A["P"]


def settings(h):
    for credit in (18, 19, 20):
        for when in ["direct"] if h else ["blank", 1, 2, 3, 4, -1, -2, -3, "clear"]:
            yield credit, when


def exposure(source, back, credit, when):
    from continuation import reserve, advance_reserved

    path = A["ROUTE"][3251]
    launch = [A["K"]] * 216 + [2893]
    jobs = [U] if type(when) is int or when == "clear" else []
    t = reserve(source, launch + path[:-1] * 3 + jobs)
    start = source.credit + source.debit
    advance_reserved(t, launch, limit=0, reverse=back)
    pending = {u: v for v, u in pairwise(path[:-1])}
    pending[3251] = None
    wait = type(when) is int
    cuts = []
    while pending or wait:
        assert not t.settled
        advance_reserved(t, limit=1, reverse=back)
        for u, v in list(pending.items()):
            if start[u] == t.credit[u] + t.debit[u]:
                continue
            local = t.words(u)[start[u] :].tobytes()
            if (u == 3251 and t.credit[u] >= credit) or (
                u != 3251
                and any(
                    k & 8 and k % 8 >= 3 and t.priority[u, k % 8 - 3] == v
                    for k in local
                )
            ):
                advance_reserved(t, [u] * 3, limit=0, reverse=back)
                cuts.append([u, len(local), 3])
                del pending[u]
        if wait:
            seen = (
                t.credit[U] - source.credit[U]
                if when > 0
                else t.debit[U] - source.debit[U]
            )
            if seen >= abs(when):
                advance_reserved(t, [U], limit=0, reverse=back)
                cuts.append([U, int(t.credit[U] + t.debit[U] - start[U]), 1])
                wait = False
    advance_reserved(t, reverse=back)
    assert t.settled
    if when == "clear":
        cuts.append([U, int(t.credit[U] + t.debit[U] - start[U]), 1])
        advance_reserved(t, [U], reverse=back)
    assert t.settled and not t.remaining

    def receipt(v):
        rows = list(t.journal(v))
        assert not any("latestForeignCredit" in z for z in rows)
        digest = sha256(
            json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        return [digest, t.page[v].tolist()]

    return cuts, [A["Q"]["suffix"](t, start), receipt(P), receipt(U)]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    assert sha256((HERE / "STORED_ORDER_PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = json.dumps(
        A["acquire"]((None, U), settings, exposure), separators=(",", ":")
    ).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as out:
            out.write(compress(raw))
    assert decompress(FILE.read_bytes()) == raw
