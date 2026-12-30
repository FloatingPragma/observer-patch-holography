"""Score independent field, seam, work and inventory readings on ordinary tickets."""

import runpy
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "read.py"))
load, tickets, price = (OLD[k] for k in ("load", "tickets", "price"))
hands, signed = OLD["hands"], OLD["signed"]


def circulation(ring, book):
    return sum(book[a, b] - book[b, a] for a, b in zip(ring, ring[1:] + ring[:1]))


def case(record, blank, group, faces, roster, q, offsets, *, held):
    s, u, _, b, w, _z, _p, _r, _y, e = group
    f, g = faces
    catcher = f[2]
    bonds = [(w, e), (f[3], f[4]), (g[5], g[4])]
    watched = set(offsets) | set(f + g)
    if held:
        field = tickets(record["drive"], roster)
        grants = record["grants"]
        arrival = record["arrival"]
        start_doors = record["before"]["doors"]
        start_price = record["before"]["catcher"][str(catcher)]
        arrival_doors = arrival["doors"]
        arrival_price = arrival["w"][str(w)]
        end_price = record["end"][str(catcher)]
        assert tickets(record["marker"], roster) == {(OLD["CLOCK"], OLD["WITNESS"]): 1}
    else:
        field = tickets(record["preparation"], roster)
        grants = record["field"]
        arrival = record["cuts"]["arrival"]
        start_doors = record["prepared"]["doors"]
        start_price = record["prepared"]["work"][str(catcher)]
        arrival_doors = arrival["panel"]["doors"]
        arrival_price = arrival["panel"]["work"][str(w)]
        end_price = record["end"]["work"][str(catcher)]
    acts = [field[a, b] - field[b, a] for a, b in bonds]
    seam, remote, repeated = acts
    assert remote == repeated and sum(field.values()) == sum(map(abs, acts))
    assert len(grants) == 6
    remaining = Counter(grants)
    for (payer, payee), n in field.items():
        remaining[payer] -= n
        remaining[payee] += n
    assert remaining == Counter(j for edge in bonds for j in edge)
    c = circulation(f, field)
    assert c == seam + remote and circulation(g, field) == -c
    before = hands(start_doors, roster, watched)
    unturned = hands(blank["baseline"], roster, watched)
    for ring, value in ((f, -c), (g, c)):
        assert (
            OLD["face_value"](ring, before, roster)
            - OLD["face_value"](ring, unturned, roster)
            == value
        )

    # W's clock distinguishes the arriving paid issue from the field commissioning.
    at = arrival["at"]
    frames = [tickets(frame, roster) for frame in record["frames"]]
    historical = tickets(
        OLD["merge"](blank["frames"][: blank["cuts"]["arrival"]["at"]]), roster
    )
    assert sum(frames[:at], Counter()) == historical
    assert sum(n for frame in frames[:at] for (_, v), n in frame.items() if v == w) == 1
    assert frames[at - 1][b, w] == 1
    arrivals = hands(arrival_doors, roster, watched)

    # Predict the continuation from paid initial price/door surveys, drive tickets and prefix.
    checkout = blank["prepared"]["work"]
    holding = Counter(
        {int(j): price(row, roster, int(j))[0] for j, row in checkout.items()}
    )
    holding.update([OLD["CLOCK"], OLD["WITNESS"]])
    baseline = holding.copy()
    hand = {int(j): price(row, roster, int(j))[1] for j, row in checkout.items()}
    hand.update(unturned)
    for (payer, payee), count in field.items():
        assert count == 1 and roster[str(payer)][0][hand[payer]] == payee
        hand[payer] = (hand[payer] + 1) % 3
    assert all(hand[j] == h for j, h in before.items())
    holding.update([s, u, u, u, u])
    for frame in frames[:at]:
        for (payer, payee), n in frame.items():
            assert n == 1 and roster[str(payer)][0][hand[payer]] == payee
            holding[payer] -= n
            holding[payee] += n
            hand[payer] = (hand[payer] + n) % 3
    assert all(hand[j] == h for j, h in arrivals.items())
    control_arrival = hands(blank["cuts"]["arrival"]["panel"]["doors"], roster, watched)
    for ring, value in ((f, -c), (g, c)):
        assert (
            OLD["face_value"](ring, arrivals, roster)
            - OLD["face_value"](ring, control_arrival, roster)
            == value
        )
    assert {j: n for j, n in holding.items() if n > 1} == {w: 2}
    assert price(arrival_price, roster, w) == (2, hand[w])
    local = {
        j: signed(
            q.get(j, 0) * (holding[j] - baseline[j])
            + offsets[j][arrivals[j]]
            - offsets[j][before[j]]
        )
        for j in offsets
    }
    source_sign = signed(q[s])
    assert {j: n for j, n in local.items() if n} == {w: source_sign}

    recipient = w
    predicted = []
    while holding[recipient] == 2:
        if len(predicted) >= len(frames) - at:
            raise ValueError("The predicted route outlasts the recorded clearance")
        payer = recipient
        recipient = roster[str(payer)][0][hand[payer]]
        predicted.append(Counter({(payer, recipient): 1}))
        holding[payer] -= 1
        holding[recipient] += 1
        hand[payer] = (hand[payer] + 1) % 3
    assert predicted == frames[at:]
    assert predicted[0] == {(w, b if seam == 1 else e): 1}
    p0, h0 = price(start_price, roster, catcher)
    p1, h1 = price(end_price, roster, catcher)
    work = p1 - p0
    charge = signed(q[catcher] * work + offsets[catcher][h1] - offsets[catcher][h0])
    assert p0 == 0 and p1 == holding[catcher] and charge == -source_sign * work
    return seam, remote, source_sign, work, charge


def main():
    old = load(HERE.parent / "books.json.gz")
    ref = load(HERE.parents[1] / "recurring_charge/books.json.gz")
    new = load(HERE / "joint.json.gz")
    readings = Counter()
    for original, held_rows in zip(old["runs"], new, strict=True):
        roster = original["roster"]
        q, offsets = OLD["meter"](roster, ref["support"], ref["reporters"])
        for group, faces, entries, additions in zip(
            old["guides"], old["faces"], original["rows"], held_rows, strict=True
        ):
            assert set(additions) == {"-1/-1", "-1/1", "1/-1", "1/1"}
            for held, rows in ((False, entries), (True, additions)):
                for name, record in rows.items():
                    a, b, sign, work, charge = case(
                        record,
                        entries["off"],
                        group,
                        faces,
                        roster,
                        q,
                        offsets,
                        held=held,
                    )
                    if held:
                        assert name == f"{a}/{b}"
                    else:
                        assert work == max(a + b, 0) - a
                    readings[a, b, sign, work, charge] += 1
    assert len(readings) == 18 and set(readings.values()) == {6}
    print("work in grants, terminal inventory relative to incoming sign")
    raw, clipped = Counter(), Counter()
    for (a, b, sgn, work, charge), repeats in sorted(readings.items()):
        candidate = max(a + b, 0) - a
        if a and b:
            raw[work == candidate] += repeats
            clipped[work == max(0, min(1, candidate))] += repeats
        assert work == int(a == -1 or b == 1)
        if sgn == 1:
            print(
                f"a={a:+}, b={b:+}, circulation={a + b:+}, work={work}, inventory={charge:+}q"
            )
    assert raw[True] == 36 and clipped[True] == 48
    print(
        "New cases: scalar continuation",
        raw[True],
        "/ 48; clipped",
        clipped[True],
        "/ 48.",
    )
    print(
        "W's first issue and the entire single-work route predicted in all 108 records."
    )


if __name__ == "__main__":
    assert __debug__
    main()
