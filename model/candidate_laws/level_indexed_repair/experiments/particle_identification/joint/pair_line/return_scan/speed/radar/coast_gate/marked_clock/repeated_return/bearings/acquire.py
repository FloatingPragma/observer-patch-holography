"""Commission the same grounded work instrument on each actual J→X receipt."""

from contextlib import contextmanager
from copy import copy
from types import SimpleNamespace
import numpy as np
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "acquire.py"))
PI = P["PI"]
# Both public laboratories import a module named acquire.
previous = sys.modules.pop("acquire", None)
METER = run_path(
    str(PI / "energy/rest_pair/optical_x/incident_burst/recoil_bearing/acquire.py")
)
if previous is not None:
    sys.modules["acquire"] = previous
J, X = P["J"], P["X"]
OLD = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


@contextmanager
def purchase_copies(ids):
    """Keep the original mounted buyer and door program on externally funded banks.

    The ordinary global resumer checks its old grant ledger at zero visits.
    Here J was funded by the registered exposure. Copy that paid history and
    reserve space for local mounted payments; admit each survey budget without
    taking any service visit. Native mounted() still produces all receipts.
    """
    meter = METER["RULER"]["survey"].__globals__
    old = meter["whole"]
    near = {X}
    for _ in range(3):
        near |= {v for u in near for v in METER["LAB"]["peers"](u)}
    watched = [ids[u] for u in near]

    def reserve(shot, fund):
        b = copy(shot)
        for field in P["NATIVE"]["FIELDS"]:
            if field not in ("near", "priority", "start", "tape"):
                setattr(b, field, getattr(shot, field).copy())
        used = b.credit + b.debit
        capacity = used.copy()
        capacity[watched] += 8192
        b.start = np.r_[np.int64(0), np.cumsum(capacity)]
        b.tape = np.zeros(int(b.start[-1]), dtype=np.uint8)
        users = np.repeat(np.arange(len(used)), used)
        offset = np.arange(len(users)) - np.repeat(np.cumsum(used) - used, used)
        b.tape[b.start[users] + offset] = shot.tape[shot.start[users] + offset]
        return b

    def admit(b, fund, limit):
        assert limit == 0
        for i, amount in fund.items():
            b.stock[i] += amount

    meter["whole"] = SimpleNamespace(reserve=reserve, advance_reserved=admit)
    try:
        yield
    finally:
        meter["whole"] = old


def campaign(mount, width, sense, extra_buyer=None):
    if mount == "work":
        original, ids, launch = P["TRAP"]["mounted"](width, sense, "flight", X)
    else:
        original, ids = P["GATE"]["cut"](width, sense, "mirror")
        launch = {"earlier_panel": f"{sense}/16/mirror/pilot/0"}
    ex = P["Exposure"](original, ids)
    ref = OLD[f"{mount}/{sense}"]
    assert (
        json.loads(json.dumps(launch)) == ref["launch"] and ex.local() == ref["first"]
    )
    panels = {}

    def survey(name, ticket):
        with purchase_copies(ids):
            measures = {r: METER["survey"](ex.b, ids, r) for r in (1, 2)}
            if extra_buyer is not None:
                wide = measures[2]
                core, watched = set(wide["near"]), set(wide["stock"])
                assert extra_buyer in core and extra_buyer not in wide["ends"]
                wide["ends"] = (*wide["ends"], extra_buyer)
                wide["rows"][str(extra_buyer)] = METER["RULER"]["survey"](
                    ex.b, core, watched, ids, extra_buyer, wide["dose"]
                )
        panels[name] = dict(
            cut=ex.local(),
            incident=ticket,
            surveys=measures,
        )

    survey("opening", None)
    raw = ex.advance
    receipts = []
    for i in range(8):
        pending = []

        def step(*args):
            x, j = ids[X], ids[J]
            credit = int(ex.b.credit[x])
            err = raw(*args)
            if int(ex.b.credit[x]) != credit:
                assert int(ex.b.credit[x]) == credit + 1
                out, inc = int(ex.b.words(j)[-1]), int(ex.b.words(x)[-1])
                assert ex.b.near[j, out % 8] == x and ex.b.priority[x, inc % 8 - 3] == j
                ticket = [J, X, out, inc, int(ex.b.debit[j]), int(ex.b.credit[x])]
                receipts.append(ticket)
                pending.append(ticket)
                assert int(ex.b.stock[x]) == 2
                survey(f"arrive{len(receipts)}", ticket)
            return err

        ex.advance = step
        paid = ex.grant(J)
        assert paid == ref["shots"][i]
        if pending:
            assert len(pending) == 1 and pending[0] in paid["tickets"]
            survey(f"settled{len(receipts)}", pending[0])
    assert len(receipts) == 3
    return dict(launch=launch, panels=panels)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for mount, widths in (("work", (3, 4)), ("coast", (8, 9))):
        for sense in (-1, 1):
            for width in widths:
                print(mount, sense, width, flush=True)
                data[f"{mount}/{sense}/{width}"] = campaign(mount, width, sense)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print(
        "Reacquired the bilateral purchases at all actual incidence and settlement cuts."
    )
