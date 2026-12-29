"""Reconstruct the received clock marks and test custody alternatives from the recorded contacts."""

from collections import defaultdict
from itertools import pairwise, product
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
X, D, B, R, L, F = 32676889, 32676894, 32676891, 32676866, 32676876, 32676874
BRIDGE = (32676879, 32676872, 32670737, 32670742, 32670739, 32670748, 32670725, R)
KINDS = ("flight", "late_grant", "late_payment", "late_repeat")


def read_row(row, reference, kind, topology):
    local = {int(u): bytearray.fromhex(words) for u, words in row["catch"].items()}
    caught = kind == "flight"
    assert local[X] == (b"\x05" if caught else b"")
    assert local[D] == (b"\x04\x02" if caught else b"\x04")
    assert list(local[B]) == [3, 0, 4, 1] and not local[R]
    credit = {u: sum(code >= 3 for code in book) for u, book in local.items()}

    # Only marks newly delivered to R matter. All earlier B marks are at
    # most two, superseded on the bypass by three. X's first credit has
    # never left X before the opening. Neither reference has reached R.
    known = defaultdict(int)
    known[reference] = credit[reference]
    received = []
    closing = None
    for segment in [[D, B, F, BRIDGE[0]], BRIDGE, *row["paths"]]:
        for payer, recipient in pairwise(segment):
            for u in (payer, recipient):
                if u in local:
                    doors, slots = topology[str(u)]
                    code = (
                        doors.index(recipient) if u == payer else 3 + slots.index(payer)
                    )
                    local[u].append(code)
            if recipient in credit:
                credit[recipient] += 1
            known[recipient] = max(known[recipient], known[payer])
            if recipient == reference:
                known[recipient] = credit[reference]
            if recipient == R:
                received.append((payer, known[R]))
        if segment[-1] == X and closing is None:
            assert segment[-3:] == [B, D, X]
            closing = credit[B]
    assert closing == row["closing"] and row["opening"] == 3
    assert row["cutoff"] == {str(u): book.hex() for u, book in local.items()}
    reports = row["receipt"]
    assert [e["kind"] for e in reports] == ["opening", "credit", "credit"]
    assert [e["clock"]["credit"] for e in reports] == [0, 1, 2]
    assert [e["version"] for e in reports] == [0, 1, 2]
    for i, (payer, stamp) in enumerate(received, start=1):
        event = reports[i]
        assert event["latestForeignCredit"] == stamp
        assert event["peer"] == [str(payer // 2), payer % 2]
        assert event["contact"] == [
            event["peer"],
            topology[str(X)][0].index(R) if payer == X else 0,
            1,
        ]
        assert event["packetLabels"] == 0
    assert [u for u, _ in received] == [BRIDGE[-2], X]
    return tuple(stamp for _, stamp in received)


def check_collar(archive):
    rows = archive["rows"]
    stamps = {}
    durations = (5, 4, 3, 2, 1, 0, 5)
    for sense, reference, program, kind in product((-1, 1), (B, X), range(7), KINDS):
        key = f"{sense}/{reference}/{program}/{kind}"
        row = rows[key]
        pair = read_row(row, reference, kind, archive["topology"])
        assert row["closing"] - row["opening"] == durations[program]
        assert row["steps"] == (7, 7, 7, 6, 5, 5, 12)[program]
        if reference == X:
            assert pair == (0, 1 if kind == "late_grant" else 2)
        elif kind != "late_repeat":
            assert pair == (3, 3 + durations[program])
        stamps[key] = pair
    assert len(rows) == len(stamps) == 112

    for sense, reference in product((-1, 1), (B, X)):
        equalities = []
        for program in range(7):
            prefix = f"{sense}/{reference}/{program}/"
            flight, local, side, repeated = [rows[prefix + kind] for kind in KINDS]
            assert flight["receipt"] == side["receipt"]
            assert flight["cutoff"][str(X)] == repeated["cutoff"][str(X)]
            assert flight["cutoff"][str(X)] != side["cutoff"][str(X)]
            assert flight["catch"][str(D)] != repeated["catch"][str(D)]
            equalities.append(flight["receipt"] == repeated["receipt"])
            p, q = (stamps[prefix + k] for k in ("flight", "late_repeat"))
            assert all((a - b) % 3 == 0 for a, b in zip(p, q))
            if reference == B:
                assert flight["receipt"] == local["receipt"]
            else:
                assert flight["receipt"] != local["receipt"]
        if reference == B:
            assert equalities[:6] == [True, True, False, True, True, False]
        else:
            assert all(equalities)


def verify():
    archives = json.loads(gzip.decompress((HERE / "reports.json.gz").read_bytes()))
    for width in ("3", "4"):
        check_collar(archives[width])
    narrow, wide = archives["3"], archives["4"]
    assert narrow["topology"] == wide["topology"]
    changed = 0
    for key, row in narrow["rows"].items():
        other = wide["rows"][key]
        assert all(row[field] == other[field] for field in row if field != "paths")
        changed += row["paths"] != other["paths"]
    assert changed == 24
    print(
        "112 trials per collar. R reads all six holds on B's reference and one pair on X's."
    )
    print(
        "The local reports agree across collars. Twenty-four donor paths have different outer segments."
    )
    print(
        "Late payments can copy both R reports, and two payments from D can also copy X's paid book."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
