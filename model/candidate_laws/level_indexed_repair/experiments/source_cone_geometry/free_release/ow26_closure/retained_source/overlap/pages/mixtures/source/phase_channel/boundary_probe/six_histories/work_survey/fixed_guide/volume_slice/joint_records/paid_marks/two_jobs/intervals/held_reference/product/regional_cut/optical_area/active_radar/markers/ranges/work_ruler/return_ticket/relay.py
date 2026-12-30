"""Find the two signed transfers that bring L's marked answer to M via Z."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MARKS = run_path(str(HERE.parents[2] / "read.py"))
load = MARKS["load"]


def issue(front, raw, ticket):
    payer = ticket[0]
    matches = [
        (i, row)
        for i, row in enumerate(front.local[payer])
        if not row[0] and row[3] == ticket
    ]
    ((idx, row),) = matches
    assert (raw[payer][idx] // 8) & 2
    return idx, row[2]


def check():
    reference = load(HERE.parents[4] / "held.json.gz")
    marked = load(HERE.parents[2] / "fresh.json.gz")
    controls = load(HERE / "relay.json.gz")
    assert len(controls) == 8
    hide_stamp = bytes(b & ~32 for b in range(256))
    vs = reference["vertices"]
    hub, mirror, caller, _ = vs
    for name in ("01/10 EE", "11/00 EE"):
        front = MARKS["Front"](
            reference["samples"][name]["zero"],
            reference["roster"],
            vs,
            MARKS["OPT"]["edges"],
        )
        routes = []
        for dwell in (0, 3):
            book = marked["samples"][name][f"2/1/9/{dwell}"]["words"]
            raw = MARKS["words"](book)
            indices = [MARKS["first"](raw[h], 2, True, True) for h in (hub, caller)]
            first, last = (
                front.local[h][i] for h, i in zip((hub, caller), indices, strict=True)
            )
            assert first[1] == mirror and last[1] == hub
            departure, leave_credit = issue(front, raw, first[3])
            forwarded, send_credit = issue(front, raw, last[3])
            assert indices[0] < forwarded
            for armed in (False, True):
                control = MARKS["words"](controls[f"{name}/{dwell}/{int(armed)}"])
                assert control.keys() == raw.keys()
                assert all(
                    tape.translate(hide_stamp) == raw[h].translate(hide_stamp)
                    for h, tape in control.items()
                )
                assert ((control[hub][forwarded] // 8) & 4 != 0) == armed
                assert MARKS["first"](control[caller], 4, True, True) == (
                    indices[1] if armed else None
                )
                if armed:
                    assert not any((b // 8) & 4 for b in control[hub][: indices[0] + 1])
                else:
                    assert all(
                        not ((b // 8) & 4) for tape in control.values() for b in tape
                    )
            earliest = MARKS["first"](raw[mirror], 2, False, True)
            assert (earliest < departure) if dwell == 0 else (earliest == departure)
            assert front.local[mirror][earliest][2] == 16 + dwell
            routes.append(
                (
                    departure,
                    leave_credit,
                    indices[0],
                    first[2],
                    forwarded,
                    send_credit,
                    indices[1],
                    last[2],
                )
            )
        assert routes[0] == routes[1]
        route = routes[0]
        assert (
            route[1] == 19
            and route[3] == route[5] == (22 if name.startswith("01") else 21)
            and route[7] == 16
        )
        print(
            name,
            "L issues / Z receives / Z issues / M receives (local credits)",
            route[1::2],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
