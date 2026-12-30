"""Read just the purchased direction reports, then audit the grants and matched tickets."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
T, S, F = 1574, 1573, 1569
MODES = ("retained", "parked", "refilled")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def relative(tickets, i, j, reverse):
    """Source, occupancy and gate outcomes are hidden. Read the four calibration/inquiry sides."""
    pair = [F, S] if reverse else [S, F]
    offset = 1
    initial = {}
    for u in pair:
        offset += i if u == S else j
        payer, _, initial[u], *_ = tickets[offset - 1]
        assert payer == u
    final = {}
    for ticket, u in zip(tickets[-2:], pair, strict=True):
        payer, _, final[u], *_ = ticket
        assert payer == u
    return (initial[S] - initial[F]) % 3, (final[S] - final[F]) % 3


def replay(doors, priorities, opening, tickets, i, j, mode, reverse):
    state = {u: list(values) for u, values in opening.items()}
    pair = (F, S) if reverse else (S, F)
    if mode == "parked":
        state[T][3] -= 1
    # A parked then locally refilled holding has the original cash and no fresh paid ticket.
    programme = [(T, False)]
    for u in pair:
        programme.extend([(u, True)] * (i if u == S else j))
    programme.extend((u, u == F) for u in pair)
    programme.extend((u, True) for u in pair)
    for (u, grant), ticket in zip(programme, tickets, strict=True):
        local = state[u]
        local[3] += int(grant)
        if local[3] == 1:
            assert ticket == [u]
            continue
        side = local[2]
        v = doors[u][side]
        local[3] -= 1
        local[2] = (side + 1) % 3
        local[0] += 1
        payee = state[v]
        payee[3] += 1
        payee[1] += 1
        assert ticket == [u, v, side, priorities[v].index(u), local[0], payee[1]]


def verify(path, parent):
    panel, earlier = load(path), load(parent)
    doors, priority = (
        {int(u): v for u, v in panel[k].items()} for k in ("doors", "priority")
    )
    assert set(panel["experiments"]) == set(earlier["cases"])
    counts = Counter()
    for donor, case in panel["experiments"].items():
        cut = {int(u): v for u, v in case["cut"].items()}
        old = earlier["cases"][donor]
        assert (
            case["grantsThroughCatch"] == 1
            and case["paymentsThroughCatch"] == old["through"]
        )
        r = old["cut"]["record"]
        assert (
            cut[T]
            == [r["debit"], r["credit"], r["hand"], r["stock"]]
            == [2322, 2320, 1, 2]
        )
        assert cut[S][3] == cut[F][3] == 1 and doors[T][cut[T][2]] == S
        settings = case["settings"]
        assert len(settings) == 54
        for reverse in (0, 1):
            for mode in MODES:
                for j in range(1, 4):
                    responses = {}
                    for i in range(1, 4):
                        suffix = f"{i}{j}/{reverse}"
                        tickets = settings[f"{mode}/{suffix}"]
                        z, out = relative(tickets, i, j, reverse)
                        replay(doors, priority, cut, tickets, i, j, mode, reverse)
                        assert z not in responses
                        responses[z] = out
                        if mode == "refilled":
                            assert tickets == settings[f"retained/{suffix}"]
                        counts[mode] += 1
                    assert [responses[k] for k in range(3)] == (
                        [2, 0, 1] if mode == "parked" else [0, 1, 2]
                    )
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    counts = verify(HERE / "books.json.gz", HERE.parent / "triples.json.gz")
    counts.update(verify(HERE / "distant.json.gz", HERE.parent / "region.json.gz"))
    assert counts == dict.fromkeys(MODES, 324)
    # The two-axis bound is attained for squared axis projections (1/2,1/2,0).
    for axis2 in [
        (1, 0, 0),
        (Fraction(1, 2), Fraction(1, 2), 0),
        (Fraction(1, 3),) * 3,
    ]:
        loss = [Fraction(3, 4) * (1 - x) for x in axis2]
        assert max(loss[:2]) >= Fraction(3, 8) and sum(loss) / 3 == Fraction(1, 2)
    print(
        "972 native trials. All relative directions fixed on retained and locally refilled catches;"
    )
    print(
        "all shift by −1/3 turn on withdrawal. At fixed reference, a single final setting distinguishes all three starts."
    )
