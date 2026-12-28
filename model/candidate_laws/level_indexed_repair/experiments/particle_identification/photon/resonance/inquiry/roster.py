"""Read the angular source fraction on a finite roster, using ordinary local inquiries."""

from functools import cache
from pathlib import Path
import runpy
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / "acquire.py"))
READER = runpy.run_path(str(HERE / "read.py"))
LAW = BASE["LAB"]
PEERS = BASE["SPHERE"].peers


@cache
def origins():
    archive = READER["load"](HERE / "books.json.gz")
    flight = archive["cases"]["flight/5"]["capture"]
    pairs = READER["book"](flight, archive["rosters"])
    return READER["follow"](pairs, 1940)


def local_books(bank, mesh):
    records = LAW["BENCH"]["words"](bank)
    rosters = {}
    for k in np.flatnonzero(bank.credit + bank.debit):
        u = 2 * mesh.names[k // 2] + int(k % 2)
        doors = PEERS(u)
        direct = [
            2 * mesh.names[j // 2] + int(j % 2) for j in bank.priority[k] if j >= 0
        ]
        assert direct == sorted(v for v in doors if v // 2 % 257 != 139)
        for side in range(3):
            if bank.sent[k, side] and bank.near[k, side] == mesh.sink:
                assert doors[side] // 2 % 257 == 139
        rosters[str(u)] = doors
    return READER["book"](records, rosters)


@cache
def start(width, reverse, origin):
    mesh, loc = BASE["opening"](width, origin)
    initial = LAW["Settlement"](mesh).advance(reverse=reverse)
    capture = local_books(initial, mesh)
    assert READER["follow"](capture, origin) == origins()[origins().index(origin) :]
    return initial, loc


def take(width, reverse, origin, grant, cut=None):
    initial, loc = start(width, reverse, origin)
    funds = {loc(160): grant}
    bank = LAW["reserve"](initial, funds)
    LAW["advance_reserved"](bank, funds, limit=0)
    if cut is None:
        bank.advance(reverse=reverse)
    else:
        while bank.credit[loc(160)] < cut and not bank.settled:
            bank.advance(limit=1, reverse=reverse)
        assert bank.credit[loc(160)] >= cut
    local_books(bank, bank.a)
    return bank.words(loc(160)).tobytes()


def readout(tape, grant):
    # The empty suffix is a direct fill at 160. Its first local paid *event*
    # is an issue once funded, even if its first later returning payer is 417.
    accepted_capture = tape[0] == 4
    incoming = [sorted(PEERS(160))[v - 3] for v in tape if v >= 3]
    if grant == 12:
        return accepted_capture and incoming[1] == 1601 and incoming[27] == 417
    assert grant == 13
    return accepted_capture and incoming[28] == 167


def acquire(width, reverse):
    records = {}
    for origin in origins():
        for grant, credit in ((12, 28), (13, 29)):
            tape = take(width, reverse, origin, grant, credit)
            records[origin, grant] = tape
    # Full books coincide in all these settings except 12. In that case the
    # 2037 suffix reproduces every positive event of 1940 before adding six.
    for grant in range(14):
        reference = take(width, reverse, 1940, grant)
        if grant != 12:
            assert reference == take(width, reverse, 2035, grant)
        else:
            for origin in origins()[1:]:
                candidate = take(width, reverse, origin, grant)
                assert candidate != reference
                if origin == 2037:
                    assert len(
                        reference
                    ) == 71 and candidate == reference + bytes.fromhex("050004010302")
    # One smaller registered setting distinguishes the specific two-link counterfeit.
    for origin, payer in ((1940, 1601), (320, 417)):
        raw = take(width, reverse, origin, 7, 4)
        assert [sorted(PEERS(160))[v - 3] for v in raw if v >= 3][3] == payer
    start.cache_clear()
    BASE["opening"].cache_clear()
    return records


if __name__ == "__main__":
    records = acquire(49, False)
    assert records == acquire(61, True)

    def selected(grant):
        return {
            origin for origin in origins() if readout(records[origin, grant], grant)
        }

    a, b = selected(12), selected(13)
    assert a == {2035, 2038} and b == {1940, 2035, 2038}
    assert all(int(s in b) - int(s in a) == int(s == 1940) for s in origins())
    print(
        "17 origins, two physical collars. Batch-12 event A:",
        sorted(a),
        "batch-13 event B:",
        sorted(b),
    )
    print(
        "P(B) − P(A) = P(origin 1940). No single batch 0–13 gives positive different payers against every alternative."
    )
