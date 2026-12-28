"""Read one notebook. Score the forecasts against the withheld terminal receipts."""

from collections import Counter
import sys

from returns import BYPASS, FINISH, HERE, STOP, packet

READER, PAYER = 32670725, 32670726
PAYEES = tuple(p[-1] for p in FINISH)


def predict(incoming, earlier, fresh):
    """The grant for the assay marks the end of 'earlier' in the local journal."""
    heard = 3 + incoming.index(PAYER)
    j = next(i for i, k in enumerate(fresh) if k < 3)
    side = fresh[j]
    stamp = sum(k >= 3 for k in earlier) + j
    return (PAYEES[side] if heard in earlier else None), side, stamp


def check():
    counts = Counter()
    dates = Counter()
    for filename in ("books.json.gz", "held.json.gz"):
        d = packet(HERE / filename)
        for label, c in d["cases"].items():
            roster = d["rosters"][int(label.split("/")[0])]
            incoming = roster[str(READER)][1]
            for name, shot in c["shots"].items():
                stages = [c["setup"], shot["flight"], shot["probe"]]
                assert stages[-1]["grants"].count(READER) == 1
                old, released, new = [
                    bytes.fromhex(s["books"].get(str(READER), "")) for s in stages
                ]
                forecast, side, date = predict(incoming, old + released, new)
                # Terminal scoring uses only other stations' books.
                booked = stages[1]["books"]
                reached = []
                for path in (*FINISH, BYPASS):
                    u, v = path[-2:]
                    if str(v) in booked:
                        assert str(v) not in stages[0]["books"]
                        assert bytes.fromhex(booked[str(v)]) == bytes(
                            [3 + roster[str(v)][1].index(u)]
                        )
                        reached.append(v)
                last = bytes.fromhex(booked.get("33358366", ""))
                if roster["33358366"][0].index(STOP[0]) in last:
                    reached.append(STOP[0])
                if name == "blank":
                    assert not reached and forecast is None
                    counts["blank"] += 1
                else:
                    (witness,) = reached
                    if witness in PAYEES:
                        assert forecast == witness
                        counts["return"] += 1
                        dates[side, date] += 1
                    else:
                        assert forecast is None and PAYEES[side] != witness
                        counts["outside"] += 1
    assert counts == {"return": 288, "outside": 192, "blank": 60}
    assert dates == {(0, 3): 78, (1, 3): 72, (2, 2): 96, (2, 3): 42}
    print(
        "32670725",
        dict(counts),
        "Return readings (door, credit)",
        sorted(dates.items()),
    )


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    check()
