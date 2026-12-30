"""Test relative clocks and a reciprocal transit on native two-station receipts.

Set each numbered caller receipt H_i=i and reflector receipt T_j=o+q*j.
Selected transfers share a positive reciprocal transit d. All other transfers
and the reflector's own turnaround need only respect strict endpoint order.
Run directly to reproduce the quiet two-volley comparisons and controls.
"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
(PREFIX_FILE,) = (HERE.parent / "ow26_closure").glob(
    "**/source_preserved/pulse_train/order/prefix.py"
)
PREFIX = run_path(str(PREFIX_FILE))
TRAIN = PREFIX["R"]["TRAIN"]


def echo_tickets(rows, chart, edge):
    """The first outward receipt and the mirror's first direct reply after it."""
    site, _, _ = PREFIX["streams"](rows, chart, edge)
    first, reply = {}, {}
    for home, ticket, received, _ in site.values():
        frame, sender, recipient, _ = ticket
        if home != edge[1]:
            continue
        if received and (sender, recipient) == edge:
            first.setdefault(frame, ticket)
        if not received and (sender, recipient) == edge[::-1] and frame in first:
            reply.setdefault(frame, ticket)
    if len(reply) != len(rows):
        raise ValueError(
            "Each echo volley must contain an outward contact and its direct reply."
        )
    return set(first.values()) | set(reply.values())


def prepare(rows, chart, edge, selection="all", include_start=True):
    """Use all direct payments or only 'echo' legs; concatenate continuing frames."""
    edge = tuple(edge)
    if selection not in ("all", "echo"):
        raise ValueError("Choose 'all' or 'echo'.")
    tickets = echo_tickets(rows, chart, edge) if selection == "echo" else None
    forms, extension = PREFIX["dated_constraints"](
        rows, chart, edge, include_start, tickets
    )
    # Set the two directional transits equal in every inequality.
    common = [(c, q, o, forward + back) for c, q, o, forward, back in forms]
    return PREFIX["reduce_forms"](common), extension


def project(forms, index):
    """Sharp open interval of a coordinate (1=q, 2=o, 3=d); None if infeasible."""
    if index not in (1, 2, 3):
        raise ValueError(
            "Choose a relative clock rate (1), origin (2), or transit (3)."
        )
    for other in (1, 2, 3):
        if other != index:
            forms = PREFIX["eliminate"](forms, other)
    if any(c <= 0 and not any(direction) for c, *direction in forms):
        return None
    lower = max((-F(f[0], f[index]) for f in forms if f[index] > 0), default=None)
    upper = min((-F(f[0], f[index]) for f in forms if f[index] < 0), default=None)
    if lower is not None and upper is not None and lower >= upper:
        return None
    return lower, upper


def accepts(prepared, q, offset, transit):
    """Check a frozen calibration and extend it strictly to every book endpoint."""
    forms, (topo, parents, dates) = prepared
    model = (1, F(q), F(offset), F(transit))
    if not all(sum(x * y for x, y in zip(f, model, strict=True)) > 0 for f in forms):
        return False
    # The original timestamp coefficients retain separate forward/return slots.
    values = (*model, model[-1])
    fixed = {
        k: sum(x * y for x, y in zip(f, values, strict=True)) for k, f in dates.items()
    }
    PREFIX["R"]["extend_dates"](topo, parents, fixed)
    return True


def main():
    pulse_train = PREFIX_FILE.parent.parent
    for archive in (pulse_train, pulse_train / "same_source"):
        for width, panel in TRAIN["load"](archive / "books.json.gz").items():
            for arm, run in panel["trials"].items():
                edge = tuple(run["continuation"]["edge"])
                rows = run["continuation"]["rounds"]["on_reply"][:2]
                assert len(rows) == 2 and run["continuation"]["opening_clocks"] == [
                    [0, 0],
                    [0, 0],
                ]
                for row in rows:
                    assert row["returned"] and all(
                        not row["words"].get(str(h)) for h in panel["sources"]
                    )
                    assert row["bids"] == run["opening_bids"]
                chart = panel["roster"]
                formed = arm == "C3"
                for start in (False, True):
                    prepared = prepare(rows, chart, edge, include_start=start)
                    bands = tuple(project(prepared[0], i) for i in (1, 2, 3))
                    if not formed:
                        assert bands == (None, None, None)
                        continue
                    if start:
                        assert bands == ((F(2, 3), 1), (-1, F(1, 2)), (0, F(1, 6)))
                        model = (F(5, 6), F(-1, 4), F(1, 24))
                    else:
                        assert bands == ((F(1, 2), 1), (-1, 1), (0, F(1, 4)))
                        model = (F(3, 4), F(1, 8), F(1, 16))
                    assert accepts(prepared, *model)
                echo = prepare(rows, chart, edge, "echo")
                assert project(echo[0], 3) == (0, F(1, 3) if formed else F(1, 6))
                model = (
                    (F(3, 4), F(1, 16), F(1, 8))
                    if formed
                    else (F(21, 16), F(-57, 32), F(1, 8))
                )
                assert accepts(echo, *model)
                print(
                    archive.name,
                    width,
                    arm,
                    "all direct",
                    bands,
                    "echo transit",
                    project(echo[0], 3),
                    "echo witness",
                    model,
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
