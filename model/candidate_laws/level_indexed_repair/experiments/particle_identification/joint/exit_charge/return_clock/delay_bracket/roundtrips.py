"""Read both receipt-gated round trips and all sixteen crossed controls."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OUTER = run_path(str(HERE / "outer_read.py"))
load, Books, price = (OUTER[k] for k in ("load", "Books", "price"))


def compare():
    OUTER["compare"]()
    src = load(HERE / "roundtrips.json.gz")
    previous = load(HERE / "outer-books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    ring, rim = old["ring"], old["rim"]
    roster = src["roster"]
    assert set(src["rows"]) == {
        f"{i}/{r}/{n}/{p}"
        for i in (0, 3)
        for r in ("return", "divert")
        for n in (0, 1)
        for p in (0, 1)
    }
    for i in (0, 3):
        a, b, t = ring[i : i + 3]
        pilot = rim[i + 1]
        assert roster[str(b)][0] == [t, pilot, a]
        for route in ("return", "divert"):
            for source in (0, 1):
                key = f"{i}/{route}/{source}"
                control = []
                for pilot_on in (0, 1):
                    row = src["rows"][f"{key}/{pilot_on}"]
                    if pilot_on:
                        assert all(
                            row[k] == previous["rows"][key][k]
                            for k in ("opening", "baseline", "admission", "cuts")
                        )
                    books = Books(roster)

                    def panel(raw):
                        return price(raw, roster, books.sent, books.credit)

                    first = [books.take(raw) for raw in row["opening"]]
                    baseline = panel(row["baseline"])
                    assert baseline[b] == (1, 0)
                    snapshots = [baseline, panel(row["admission"])]
                    science = []
                    for step in row["cuts"]:
                        tkt = books.take(step["entries"])
                        science.append(tkt)
                        snapshots.append(panel(step["panel"]))
                    assert len(science) == 3 * source
                    if not pilot_on:
                        assert (
                            not first
                            and not row["closing"]
                            and not row["ack1"]
                            and not row["ack2"]
                        )
                        control = snapshots
                        continue
                    assert snapshots == control
                    assert len(first) == 2
                    m1 = first[-1]
                    assert books.events[m1] == [pilot, b, 1, 1]
                    if source:
                        A, B, C = science
                        assert books.events[B][:2] == [b, t] and B[1:] == (0, 1)
                        assert (
                            books.events[A][0:2] == [a, b] and books.events[C][0] == t
                        )
                        # No response leaves b before its science issue, even
                        # if an acknowledgment could use a different payee.
                        assert not any(
                            event[1] == "out" and books.events[event[0]][0] == b
                            for event in books.past[B, "out"]
                        )
                    stock, door = snapshots[-1][b]

                    def response(block):
                        nonlocal stock, door
                        assert 1 <= len(block) <= 3
                        for j, (grant, raw) in enumerate(block):
                            assert grant == int(stock < 2)
                            stock += grant - 1
                            ticket = books.take(raw)
                            assert ticket[:2] == (b, door)
                            door = (door + 1) % 3
                            assert (j == len(block) - 1) == (
                                books.events[ticket][1] == pilot
                            )
                        return ticket

                    ack1 = response(row["ack1"])
                    closes = [books.take(raw) for raw in row["closing"]]
                    assert (
                        len(closes) == 6
                        and sum(books.events[tkt][1] == b for tkt in closes) == 1
                    )
                    m2 = closes[-1]
                    assert books.events[m2][:3] == [pilot, b, 3]
                    stock += 1
                    ack2 = response(row["ack2"])
                    assert ack1 == (b, 1, 1) and ack2 == (b, 1, 2)
                    assert [books.events[tkt][3] for tkt in (ack1, ack2)] == [2, 4]
                    seq = [(m1, "out"), (m1, "in")]
                    if source:
                        seq.extend([(A, "in"), (B, "out")])
                    seq.extend(
                        [
                            (ack1, "out"),
                            (ack1, "in"),
                            (m2, "out"),
                            (m2, "in"),
                            (ack2, "out"),
                            (ack2, "in"),
                        ]
                    )
                    assert all(x in books.past[y] for x, y in zip(seq, seq[1:]))
                    print(
                        key,
                        "opening mark/answer and closing mark/answer on pilot credits 1/2 and 3/4;",
                        [sum(g for g, _ in row[label]) for label in ("ack1", "ack2")],
                        "extra response grants.",
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
