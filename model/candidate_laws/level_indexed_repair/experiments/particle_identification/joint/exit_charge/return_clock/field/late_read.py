"""Compare the local dates and the independently paid panels before and after the field."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "read.py"))
load, prices, tickets, base = (
    LAB[k] for k in ("load", "prices", "field_tickets", "BASE")
)


def compare():
    original = load(HERE / "books.json.gz")
    late = load(HERE / "late.json.gz")
    ring, rim = late["ring"], late["rim"]
    assert (ring, rim) == (original["ring"], original["rim"])
    sites = ring + rim
    q = dict(zip(sites, LAB["RET"]["effective_meter"](sites), strict=True))
    for group, prev in zip(late["groups"], original["groups"], strict=True):
        roster = group["roster"]
        assert roster == prev["roster"]
        offsets = {u: [0] * 3 for u in rim}
        for u in ring:
            values = [0]
            for v in roster[str(u)][0]:
                values.append(values[-1] + q[u] - q[v])
            assert values[-1] == 0
            offsets[u] = values[:-1]
        contrasts = {}
        for name, settings in group["settings"].items():
            early = prev["settings"][name]
            mode, kind = name.split("/")
            prepared, pc = tickets(early["field"], roster)
            dark = settings["blank"]
            assert dark["early"] == {} and dark["field"] == early["field"]
            assert (
                dark["arrival"] == early["opening"]
                and dark["after"] == early["pre"]
                and not dark["free"]
            )
            reference = [
                prices(dark["arrival"], roster, Counter(), Counter()),
                prices(dark["after"], roster, prepared, pc),
            ]
            for i in (0, 3):
                row, prior = settings[str(i)], early["cases"][str(i)]
                a, b, t = ring[i : i + 3]
                incoming, ic = tickets(row["early"], roster)
                assert row["early"] == prior["cuts"][0][
                    "entries"
                ] and incoming == Counter({(a, b): 1})
                assert row["funds"] == dark["funds"] == early["grants"]
                assert row["field"] == dark["field"]
                assert row["after"] == prior["cuts"][0]["panel"]
                assert row["free"] == prior["cuts"][1:]
                peaks = [
                    prices(row["arrival"], roster, incoming, ic),
                    prices(row["after"], roster, prepared + incoming, pc + ic),
                ]
                for k, (stage, blank) in enumerate(zip(peaks, reference, strict=True)):
                    inventory, work = {}, {}
                    for u in sites:
                        n, h = stage[u]
                        n0, h0 = blank[u]
                        work[u] = n - n0
                        inventory[u] = q[u] * (n - n0) + offsets[u][h] - offsets[u][h0]
                    assert {u: x for u, x in inventory.items() if x} == {b: q[a]}
                    assert {u: x for u, x in work.items() if x} == {b: 1}
                    assert stage[b][0] == k + 1
                if mode != "00" and kind == "live":
                    joined = row["early"][str(b)] + row["field"][str(b)]
                    first, field = bytes.fromhex(joined)
                    assert roster[str(b)][1][first - 3] == a
                    if mode == "++":
                        assert 0 <= field < 3 and roster[str(b)][0][field] == t
                    else:
                        assert 3 <= field < 6 and roster[str(b)][1][field - 3] == t
                path = LAB["RET"]["contacts"]({"cuts": row["free"]}, roster)
                outgoing = path[0]
                assert outgoing[0] == b
                saved = base["terminal_savings"](
                    dark["after"], row["free"][-1]["panel"], rim
                )
                contrasts[mode, kind, i] = (
                    int(outgoing[1] == t),
                    base["differential"](saved),
                )
        for kind in ("live", "preset"):
            (t0, w0), (t1, w1) = [
                tuple(
                    x - y
                    for x, y in zip(
                        contrasts["++", kind, i], contrasts["--", kind, i], strict=True
                    )
                )
                for i in (0, 3)
            ]
            assert (t0, t1, w0, w1) == (-1, -1, -2 * q[ring[0]], -2 * q[ring[3]])
            assert t0 - t1 == 0 and w0 - w1 == -4 * q[ring[0]]
    print("Both local middle clocks date the current after the first science receipt.")
    print(
        "Live and preset: four-way next-tip contrast 0; signed capture contrast -4/3."
    )


if __name__ == "__main__":
    compare()
