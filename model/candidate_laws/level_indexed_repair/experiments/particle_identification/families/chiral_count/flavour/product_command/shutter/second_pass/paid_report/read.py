"""Recover three binary comparisons solely from signed, individually dated books."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(words, chart):
    outgoing, incoming = defaultdict(list), defaultdict(list)
    for site, text in words.items():
        u = int(site)
        for byte in bytes.fromhex(text):
            side, mark = byte % 8, byte // 8
            assert side < 6
            if side < 3:
                outgoing[u, chart["doors"][site][side]].append(mark)
            else:
                incoming[chart["priority"][site][side - 3], u].append(mark)
    assert {edge: tags for edge, tags in outgoing.items() if edge[1] != -1} == incoming
    return Counter({edge: len(tags) for edge, tags in outgoing.items()})


def order_from_catcher(panel, original, target, donors):
    tape = bytes.fromhex(panel["words"][target])
    ready = bytes.fromhex(original["ready"]["words"][target])
    assert tape.startswith(ready) and len(tape) == len(ready) + 3
    window = tape[len(ready) :]
    assert set(window) == {59, 60, 61}
    return tuple(
        donors.index(original["priority"][target][byte % 8 - 3]) for byte in window
    )


def local_reading(text, chart, site, target):
    signs = []
    for byte in bytes.fromhex(text):
        side, mark = byte % 8, byte // 8
        direction = "doors" if side < 3 else "priority"
        peer = chart[direction][str(site)][side % 3]
        if peer == target:
            assert mark == 7
            signs.append("send" if side < 3 else "receive")
    assert sorted(signs) == ["receive", "send"]
    return int(signs[0] == "receive")


def verify(original, new):
    donors, target = original["donors"], original["target"]
    target_id = str(target)
    sites = set()
    reports, shared = {}, {}
    signatures = {}
    for key, row in new["cases"].items():
        name, policy = key.split("/")
        panel = original["trials"][name][0]
        assert new["admissions"] == {
            f"{u}/{len(bytes.fromhex(panel['words'][str(u)]))}": [3] for u in donors
        }
        order = order_from_catcher(panel, original, target_id, donors)
        assert "".join(map(str, order)) == name
        bits = tuple(
            local_reading(row["reports"][str(u)], new, u, target) for u in donors
        )
        expected = tuple(
            int(order.index((j + 1) % 3) < order.index((j + 2) % 3)) for j in range(3)
        )
        if policy == "read":
            assert bits == expected
        elif policy == "invert":
            assert bits == tuple(1 - v for v in expected)
        else:
            assert policy == "blind" and bits == (1, 0, 1)
        reports[name, policy] = bits
        if policy == "blind":
            assert (
                shared.setdefault("blind report words", row["reports"])
                == row["reports"]
            )
        counts = contacts(row["reports"], new)
        assert counts.total() == 12
        assert all(counts[target, u] == counts[u, target] == 1 for u in donors)
        assert all(counts[u, v] == 1 for u in donors for v in new["doors"][str(u)])
        free = contacts(row["free"], new)
        assert free.total() == 393
        assert row["collected"] == panel["collected"] + sum(
            v for (u, w), v in (counts + free).items() if w == -1
        )
        # Check identities that should survive both order choice and analyzer setting.
        for prop, value in (
            ("counts", counts),
            ("free", row["free"]),
            ("pages", row["pages"]),
            ("collection", row["collected"]),
            ("initial grants", panel["funding"]),
        ):
            assert shared.setdefault(prop, value) == value
        exterior = (set(panel["words"]) | set(row["reports"]) | set(row["free"])) - {
            target_id
        }
        sites.update(exterior)
        if policy == "read":
            signatures[name] = {
                u: (
                    panel["words"].get(u, "")
                    + row["reports"].get(u, "")
                    + row["free"].get(u, ""),
                    tuple(
                        sorted(
                            (k, tuple(v)) for k, v in row["pages"].get(u, {}).items()
                        )
                    ),
                )
                for u in exterior
            }
    assert (
        len(reports) == 18
        and len(set(reports[n, "read"] for n in original["trials"])) == 6
    )
    # A changed local reporter on the reversed order mimics the entire direct
    # exterior transcript, not just its three displayed bits.
    for name in original["trials"]:
        reverse = name[::-1]
        direct = new["cases"][name + "/read"]
        inverted = new["cases"][reverse + "/invert"]
        assert direct == inverted
        a = original["trials"][name][0]
        b = original["trials"][reverse][0]
        assert a["pages"] == b["pages"] and a["funding"] == b["funding"]
        assert {u: w for u, w in a["words"].items() if u != target_id} == {
            u: w for u, w in b["words"].items() if u != target_id
        }
    positive, negative = ("012", "210"), ("021", "120")
    for u in sites:

        def population(names):
            return Counter(signatures[n].get(u, ("", ())) for n in names)

        assert population(positive) == population(negative)
    for names, should_match in ((positive, False), (negative, True)):
        for name in names:
            a, b, _ = reports[name, "read"]
            assert (a == b) == should_match
    return reports, len(sites), counts.total(), free.total()


def check_replay(results):
    reports, count, paid, free = results
    readings = {n: "".join(map(str, b)) for (n, k), b in reports.items() if k == "read"}
    values = [
        [readings["012"], readings["021"]],
        [f"{len(set(readings.values()))}/{len(readings)}", str(paid), str(free)],
        [str(count), "4/4"],
        ["0"],
    ]
    replay = json.loads((HERE / "replay.json").read_text())
    assert (replay["id"], replay["rows"]) == ("paid-catcher-order", ["OW-01"])
    for frame, expected in zip(replay["frames"], values, strict=True):
        assert (HERE / frame["evidence"]).is_file()
        assert [row["value"] for row in frame["values"]] == expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old, new = archive(HERE.parent / "books.json.gz"), archive(HERE / "books.json.gz")
    assert len(old) == len(new) == 2
    assert old[0]["priority"]["33363974"] != old[1]["priority"]["33363974"]
    a, b = [verify(o, row) for o, row in zip(old, new, strict=True)]
    assert a == b
    check_replay(a)
    print(
        "Order reports:",
        {n: "".join(map(str, bits)) for (n, p), bits in a[0].items() if p == "read"},
    )
    print(
        f"All {a[1]} individual outside notebooks have identical distributions on the two enrolled populations."
    )
    print(
        "Two signed comparison bits distinguish the populations on every trial; 393 subsequent free tickets agree."
    )
