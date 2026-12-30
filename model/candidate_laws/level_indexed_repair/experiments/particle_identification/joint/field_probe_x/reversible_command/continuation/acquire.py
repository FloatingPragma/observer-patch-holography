"""Compare serial, simultaneous and adaptive purchases after measured door turns or catches."""

from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))
N, W, P, Z = RIG["CREW"]
CREW = (N, W, P, Z)
OUT = tuple(RIG["OUT"])
WATCH = CREW + OUT
SITE = {"N": N, "W": W, "P": P, "Z": Z}
LOADS = ("empty", "N", "W", "Z", "P", "WPZZ", "NNZZ", "WPNZ")
OPERATIONS = {"idle": (), "plus": (P, P, P, N), "minus": (N, N)}


def exposure(lab, funds=(), turns=(), captured=False):
    """Admit all specified science units before permitting any science issue.

    Guide jobs instead receive one grant each, and every recipient's deposit
    is retired before the next guide instruction. Science outputs are retained.
    """
    assert not (funds and turns)
    b = lab.b
    assert not b.mask.any()
    before = RIG["snapshot"](lab)
    cut = {u: int(b.credit[lab.ids[u]] + b.debit[lab.ids[u]]) for u in WATCH}
    sink = int(b.stock[b.a.sink])
    tickets = []

    def pay(payer):
        lab.command([lab.ids[payer]])
        t = lab.ticket(payer)
        assert t[0] == payer and t[1] in WATCH
        assert t[2] < 3 and 3 <= t[3] < 6
        tickets.append(t)
        return t[1]

    for payer in turns:
        lab.funds(payer, 1)
        recipient = pay(payer)
        lab.park(recipient)
    if captured:
        assert not turns and len(funds) == 1 and b.stock[b.a.sink] >= 1
        # The coupon is the one parked by commissioned() on this exact cut.
        b.stock[b.a.sink] -= 1
    for payer in funds:
        lab.funds(payer, 1)
    for _ in range(150):
        # When many grants are present, each issue is a legal serial visit.
        payer = next((u for u in CREW if b.stock[lab.ids[u]] > 1), None)
        if payer is None:
            break
        pay(payer)
    else:
        raise AssertionError(
            "Four-site investigation exceeded its finite job allowance"
        )
    after = RIG["snapshot"](lab)
    pages = {str(u): b.words(lab.ids[u])[cut[u] :].tobytes().hex() for u in WATCH}
    assert sum(len(w) // 2 for w in pages.values()) == 2 * len(tickets)
    assert all(after[str(u)][0] == before[str(u)][0] == 1 for u in CREW)
    assert sum(after[str(u)][0] - before[str(u)][0] for u in OUT) == len(funds)
    assert int(b.stock[b.a.sink]) - sink == len(turns) - int(captured)
    return dict(before=before, tickets=tickets, words=pages, after=after)


def continuations(lab):
    batch = RIG["copy"](lab)
    probe = RIG["copy"](lab)
    serial = [exposure(lab, funds=(N,)) for _ in range(7)]
    combined = exposure(batch, funds=(N,) * 6)
    assert serial[5]["after"] == combined["after"]
    # The only science grant ends at a passive catcher, which signs the
    # terminal leaf's ticket. Read the actual payer there as the branch.
    first = exposure(probe, funds=(N,))
    leaf, catcher = first["tickets"][-1][:2]
    assert leaf in (W, P, Z) and catcher in OUT
    doors = RIG["PEERS"](leaf)
    start = doors.index(N)
    front, back = (doors[(start + k) % 3] for k in (1, 2))
    assert {front, back} == {u for u in doors if u != N}
    second_source = N if catcher == front else leaf
    assert catcher in (front, back)
    adaptive = [
        first,
        exposure(probe, funds=(second_source,)),
        exposure(probe, funds=(N,)),
    ]
    for stage, source in zip(adaptive, (N, second_source, N), strict=True):
        stage["source"] = source
    return dict(serial=serial, batch=combined, adaptive=adaptive)


def campaign(width, sense, previous):
    flight, cuts = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(6, 7, 8))
    cut = cuts[1]
    assert json.loads(json.dumps(flight)) == previous["flight"]
    assert flight["tickets"][6][1] == N
    base, setup = RIG["commissioned"](cut, N)
    assert json.loads(json.dumps(setup)) == previous["stops"]["N"]["preparation"]
    chart = {
        str(v): [
            [base.names.get(int(j)) for j in arr[base.ids[v]]]
            for arr in (base.b.near, base.b.priority)
        ]
        for v in WATCH
    }
    assert chart == previous["stops"]["N"]["chart"]
    assert all(
        base.b.near[base.ids[u], base.b.hand[base.ids[u]]]
        == base.ids[W if u == N else N]
        for u in CREW
    )
    configurations = {}
    for offsets in product(range(3), repeat=4):
        lab = RIG["copy"](base)
        payers = tuple(u for u, k in zip(CREW, offsets, strict=True) for _ in range(k))
        turning = exposure(lab, turns=payers)
        start = turning["after"]
        # Count physical issue/receipt pairs; a turn has no free rotor assignment.
        assert len(turning["tickets"]) == sum(offsets)
        row = dict(turns=turning, start=start)
        row.update(continuations(lab))
        configurations["".join(map(str, offsets))] = row
    preludes = {}
    for label in LOADS:
        funds = () if label == "empty" else tuple(SITE[c] for c in label)
        preludes[label] = {}
        for op, turns in OPERATIONS.items():
            lab = RIG["copy"](base)
            command = exposure(lab, turns=turns)
            load = exposure(lab, funds=funds)
            row = dict(command=command, prelude=load, start=load["after"])
            row.update(continuations(lab))
            preludes[label][op] = row
    alternate, (other,) = RIG["FORK"]["catch"](width, sense, Z, True, stop_numbers=(8,))
    assert json.loads(json.dumps(alternate)) == previous["alternate"]
    captures = {}
    for label, stopped in zip(("W", "N", "P", "Z"), (*cuts, other), strict=True):
        at = SITE[label]
        laboratory, prep = RIG["commissioned"](stopped, at)
        prev = previous["stops"][label]
        assert (
            json.loads(json.dumps(prep)) == prev["preparation"]
            and prev["chart"] == chart
        )
        prelude = exposure(laboratory, funds=(at,), captured=True)
        ref = prev["rows"]["catch/idle"]
        assert (
            prelude["tickets"] == ref["science"] and prelude["after"] == ref["stopped"]
        )
        row = dict(preparation=prep, prelude=prelude, start=prelude["after"])
        row.update(continuations(laboratory))
        captures[label] = row
    return dict(
        captures=captures,
        flight=flight,
        preparation=setup,
        chart=chart,
        offsets=configurations,
        preludes=preludes,
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    prior = json.loads(gzip.decompress((HERE.parent / "current.json.gz").read_bytes()))
    result = {}
    for width, sense in ((5, 1), (6, -1)):
        label = f"{width}/{sense}"
        result[label] = campaign(width, sense, prior[label])
        print(
            f"Verified {label}: 81 door settings, 24 source/command controls and 4 captures",
            flush=True,
        )
    archive = HERE / "books.json.gz"
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    main()
