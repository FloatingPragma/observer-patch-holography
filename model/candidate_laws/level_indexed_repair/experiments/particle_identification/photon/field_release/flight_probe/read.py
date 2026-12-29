"""Score the independently received probe and the controls from both ends of every payment."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "read.py"))
load, face = FIELD["load"], FIELD["face_read"]
OUTPUT = (160, 1992, 1999)
CLOSE = (1601, 1617, 1996)


def mute(record):
    return {
        u: bytes(w & 7 for w in bytes.fromhex(raw)).hex() for u, raw in record.items()
    }


def add(a, b):
    joined = a.copy()
    for u, tape in b.items():
        joined[u] = joined.get(u, "") + tape
    return joined


def one_path(path, mark, roster):
    record = {}
    for u, v in zip(path, path[1:]):
        side = roster[str(u)].index(v)
        slot = sorted(roster[str(v)]).index(u) + 3
        record = add(
            record,
            {
                str(u): bytes([8 * mark + side]).hex(),
                str(v): bytes([8 * mark + slot]).hex(),
            },
        )
    return record


def main():
    d = load(HERE / "books.json.gz")
    base = load(HERE.parents[1] / "flight_field_energy/books.json.gz")
    r, rows = d["roster"], d["rows"]
    assert d["faces"] == base["faces"] and len(rows) == 52
    first = {s: base["rows"]["1/002000/" + s] for s in ("flight", "local", "dark")}
    next_path = {
        1992: [1936, 2033, 2038, 2033, 1992],
        1999: [1936, 2033, 2038, 2037, 1994, 1999],
    }
    # Rebuild the unchanged downstream track rather than naming an inferred flight energy.
    tail = [2011, 2004, 2007, 2002, 2013, 1988, 1991, 1984, 1825, 320, 417, 160]
    next_path[160] = [1936, 2033, 2038, 2037, 1994] + tail
    numbers = {}
    observations = {}
    for key, row in rows.items():
        mount, source, timing, flag = key.split("/")
        mark = int(flag)
        ordinary = mount in ("base", "matched", "held")
        assert row["donor"] == first[source]["grant"]
        initial, at = row["initial"], row["atProbe"]
        assert initial["history"] == {}
        assert at["history"] == (
            first[source]["capture"]
            if timing == "capture" or source == "dark"
            else first[source]["cut"]["history"]
        )
        # The report at each boundary station independently witnesses its ready side.
        fields = []
        for cut in (initial, at):
            plain = {
                "doorReports": {
                    u: mute(report) for u, report in cut["doorReports"].items()
                }
            }
            fields.append(tuple(face(f, plain, r) for f in d["faces"]))
        b = {
            "base": (4, -1),
            "matched": (2, 1),
            "held": (3, 1),
            "one_door": (1, 2),
            "compensated": (2, 1),
        }[mount]
        diff = (-2, 2) if source == "flight" else (0, 0)
        assert fields == [b, tuple(v + w for v, w in zip(b, diff))]
        for arm, exp in row["shots"].items():
            on = arm == "on"
            assert exp["donor"] == (1936 if on else 162)
            if not ordinary or source == "flight":
                target = 1992
            elif source == "local":
                target = 1999
            else:
                target = 160
            expected = first[source]["capture"]
            if on:
                expected = add(expected, one_path(next_path[target], mark, r))
            assert exp["final"] == expected
            closing = {}
            for c, u in zip(CLOSE, OUTPUT, strict=True):
                closing = add(closing, one_path([c, u], 0, r))
            assert exp["closed"] == add(expected, closing)
            for u in OUTPUT:
                attempts = exp["cost"][str(u)]
                assert all(a == [False, {}] for a in attempts[:-1])
                success, report = attempts[-1]
                links = FIELD["tickets"](mute(report), r)
                assert success and links.total() == 1 and next(iter(links))[0] == u
                assert len(attempts) - 1 == 2 - int(
                    u == 160 and source != "dark" or on and target == u
                )
            records = FIELD["tickets"](mute(exp["final"]), r)
            counts = tuple(
                sum(n for (_, v), n in records.items() if v == u) for u in OUTPUT
            )
            numbers[mount, source, timing, mark, on] = counts
            # The original wave and the second passage can overlap in time.
            # The disjoint suffixes guarantee complete serial books on these preparations.
            twin = rows[f"{mount}/{source}/capture/{flag}"]["shots"][arm]
            assert exp == twin
        observations[mount, source, timing, mark] = (
            fields,
            at["history"],
            row["shots"]["on"]["final"],
        )
    for s in ("flight", "local"):
        expected = (-1, 1, 0) if s == "flight" else (-1, 0, 1)
        for mount in ("base", "matched", "held"):
            for timing in ("pass", "capture"):
                for mark in (0, 1):

                    def counts(t, on):
                        return numbers[mount, t, timing, mark, on]

                    connected = [
                        a - b - c + d
                        for a, b, c, d in zip(
                            counts(s, True),
                            counts(s, False),
                            counts("dark", True),
                            counts("dark", False),
                            strict=True,
                        )
                    ]
                    assert tuple(connected) == expected
    for timing in ("pass", "capture"):
        for mark in (0, 1):

            def surveyed(m):
                cut = rows[f"{m}/local/{timing}/{mark}"]["initial"]["doorReports"]
                return {
                    int(u): next(w & 7 for w in bytes.fromhex(report[u]) if w & 7 < 3)
                    for u, report in cut.items()
                }

            standard = surveyed("matched")
            single = surveyed("one_door")
            restored = surveyed("compensated")
            assert {u for u in standard if standard[u] != single[u]} == {2038}
            assert {u for u in standard if standard[u] != restored[u]} == {
                1992,
                2038,
                2047,
            }
            assert (standard[2038], single[2038], restored[2038]) == (1, 2, 2)
            ordinary = observations["matched", "local", timing, mark]
            clone = observations["compensated", "local", timing, mark]
            assert ordinary[:2] == clone[:2] and ordinary[2] != clone[2]
            assert observations["one_door", "local", timing, mark][2] == clone[2]

            def isolated(m, s):
                rec = observations[m, s, timing, mark][2]
                old = first[s]["capture"]
                assert all(rec.get(u, "").startswith(raw) for u, raw in old.items())
                return {
                    u: tape[len(old.get(u, "")) :]
                    for u, tape in rec.items()
                    if tape != old.get(u, "")
                }

            assert isolated("base", "flight") == isolated("one_door", "local")
    print(
        "Fixed probe: 1992 after the distant flight, 1999 after the replacement, 160 when alone. Held background agrees."
    )
    print(
        "Connected receiver counts (-1,+1,0) and (-1,0,+1). Early and delayed complete probe reports match."
    )
    print(
        "Equal field pairs (2,1) before and after, equal source and prior science receipts, different paid probe catchers."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
