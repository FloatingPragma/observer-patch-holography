"""Reconstruct pair pages from signed tickets and compare labelled, staggered and sole admissions."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "read.py"))
V = PREVIOUS["VERTEX"]
load = PREVIOUS["load"]
A, B, D = 32670734, 32670729, 33358352


def origins(science, axis, chart, ring, rim):
    """Reconstruct first-copy source-pair pages using only each signer's local order."""
    mask = defaultdict(int, {u: 4 for u in rim})
    mask[ring[axis]], mask[ring[axis + 3]] = 1, 2
    words = {int(u): bytes.fromhex(ws) for u, ws in science.items()}
    seen, credits, sent, heard = Counter(), Counter(), Counter(), Counter()
    pending, pages = {}, {}
    todo = sum(map(len, words.values()))
    while todo:
        used = 0
        for u, tape in words.items():
            while seen[u] < len(tape):
                word = tape[seen[u]]
                op, ink = word % 8, word // 8
                if op < 3:
                    v = chart[str(u)][0][op]
                    assert ink == mask[u]
                    pending[u, v, sent[u, v]] = (ink, pages.get(u))
                    sent[u, v] += 1
                else:
                    v = chart[str(u)][1][op - 3]
                    ticket = (v, u, heard[v, u])
                    if ticket not in pending:
                        break
                    tag, origin = pending[ticket]
                    assert ink == tag
                    heard[v, u] += 1
                    credits[u] += 1
                    joined = mask[u] | ink
                    if mask[u] != joined == 3:
                        pages.setdefault(u, (u, credits[u]))
                    mask[u] = joined
                    if origin is not None:
                        pages.setdefault(u, origin)
                seen[u] += 1
                used += 1
        assert used
        todo -= used
    assert heard == sent
    return mask, pages


def solo_read(raw, n, source):
    """There is only one mobile grant. Follow it until the empty catcher stops it."""
    sites = raw["sites"]
    chart = raw["chart"]
    tapes = {
        sites[int(j)]: bytes.fromhex(ws) for j, ws in raw["singles"][n][source].items()
    }
    ring, rim = sites[:6], sites[6:12]
    a = source % 3
    mask = {u: 0 if u in ring else 4 for u in ring + rim}
    mask[ring[a]], mask[ring[a + 3]] = 1, 2
    u = ring[source]
    pos, credit = Counter(), Counter()
    page = {}
    while u in ring:
        door = tapes[u][pos[u]]
        assert door < 3
        pos[u] += 1
        v = chart[str(u)][0][door]
        incoming = tapes[v][pos[v]]
        assert incoming == 3 + chart[str(v)][1].index(u)
        word = 8 * mask[u] + incoming
        pos[v] += 1
        credit[v] += 1
        joined = mask[u] | mask[v]
        if joined == 3 and joined != mask[v]:
            page.setdefault(v, [v, credit[v]])
        mask[v] = joined
        if u in page:
            page.setdefault(v, page[u])
        u = v
    assert all(pos[u] == len(ws) for u, ws in tapes.items())
    return [rim.index(u), word, page.get(u)]


def read_arm(arm, a, chart, ring, rim, paths):
    science = arm["science"]
    mask, pages = origins(science, a, chart, ring, rim)
    stops = [j for j, u in enumerate(rim) if str(u) in science]
    assert arm["field"] == PREVIOUS["tickets"]([B, A], chart)
    results = []
    for i, stamp, shot in zip(stops, arm["caught"], arm["payments"], strict=True):
        u = rim[i]
        assert (list(pages[u]) if u in pages else None) == stamp
        assert shot["analyzer"] == shot["recipient"] == stamp
        path = paths[i] + [B, D]
        expected = PREVIOUS["tickets"](path, chart)
        for h, ws in expected.items():
            assert (
                shot["route"][h]
                == bytes(op + 8 * mask[u] for op in bytes.fromhex(ws)).hex()
            )
        assert shot["route"].keys() == expected.keys()
        results.append((i, shot["route"][str(A)], tuple(stamp) if stamp else None))
    return results


def main():
    p = load(HERE / "reports.json.gz")
    old = load(HERE.parent / "releases.json.gz")
    raw = load(V["standard"]["PAIRED"] / "books.json.gz")
    ring, rim = raw["sites"][:6], raw["sites"][6:12]
    weights = V["signed"]["effective_meter"](ring + rim)[6:]
    for priority, doc in p.items():
        chart = old["chart"].copy()
        if priority == "reverse":
            for u in ring:
                doors, ins = chart[str(u)]
                chart[str(u)] = (doors, ins[::-1])
        assert len(doc["solo_menu"]) == 4374
        solo_pages = Counter()
        for n in range(729):
            for source in range(6):
                key = f"{n}/{source}"
                result = solo_read(raw, n, source)
                assert result == doc["solo_menu"][key]
                i, word, stamp = result
                selected = stamp == [ring[i], 2]
                assert selected == (key in doc["singles"])
                if selected:
                    assert word // 8 == 3
                    (one,) = read_arm(
                        doc["singles"][key], source % 3, chart, ring, rim, old["paths"]
                    )
                    solo_pages[one] += 1
        assert sorted(solo_pages.values()) == [15] * 6
        # Check that mounting the analyzer preserved the published marked
        # source experiment, including both orders of the staggered controls.
        reference = load(
            HERE.parents[1]
            / "source_pages"
            / ("held.json.gz" if priority == "reverse" else "books.json.gz")
        )
        certified = set()
        for key, earlier in reference.items():
            stopped = earlier["4/joint"]
            i, j = sorted(int(index) - 6 for index in stopped if 6 <= int(index) < 12)
            if (j - i) % 6 in (1, 5) and all(
                stopped[str(k + 6)][1] == [k, 2] for k in (i, j)
            ):
                certified.add(key)
        assert certified == doc["pairs"].keys()
        duplicate = whole = 0
        paid_routes = {}
        for key, arms in doc["pairs"].items():
            n, a = map(int, key.split("/"))
            for order in ("joint", "ab", "ba"):
                prior = reference[key]["4/" + order]
                assert arms[order]["science"] == {
                    str(raw["sites"][int(i)]): record[0] for i, record in prior.items()
                }
                retained = [prior[str(i)][1] for i in range(6, 12) if str(i) in prior]
                assert arms[order]["caught"] == [
                    None if pair is None else [ring[pair[0]], pair[1]]
                    for pair in retained
                ]
            comparison = {
                order: read_arm(arm, a, chart, ring, rim, old["paths"])
                for order, arm in arms.items()
            }
            joint = comparison["joint"]
            (i, wi, si), (j, wj, sj) = joint
            assert (j - i) % 6 in (1, 5) and si == (ring[i], 2) and sj == (ring[j], 2)
            assert wi == wj == "3b3a" and all(x in solo_pages for x in joint)
            stock = [1 + int(h in (a, a + 3)) for h in range(6)]
            meets = False
            for h, u in enumerate(ring):
                for word in bytes.fromhex(arms["joint"]["science"].get(str(u), "")):
                    stock[h] += 1 if word % 8 >= 3 else -1
                    meets |= stock[h] == 3
            assert meets
            whole += {weights[i], weights[j]} == {-1, 1}
            serial = [
                any(
                    arms[o]["payments"][idx] == arms["joint"]["payments"][idx]
                    for o in ("ab", "ba")
                )
                for idx in range(2)
            ]
            assert sum(serial) == 1
            duplicate += sum(serial)
            for idx, target in enumerate(joint):
                paid_routes[target] = arms["joint"]["payments"][idx]
        for key, arm in doc["singles"].items():
            n, source = map(int, key.split("/"))
            result = read_arm(arm, source % 3, chart, ring, rim, old["paths"])[0]
            assert arm["payments"][0] == paid_routes[result]
        expected = (46, 16) if priority == "original" else (44, 14)
        assert (duplicate, whole) == expected
        print(
            priority,
            duplicate,
            "paired certificates, two distinct feeder pages each;",
            whole,
            "opposite whole-unit pairs.",
        )
        print(
            "One matched staggered output per pair. All six individual dated reports reproduced",
            "by 15 sole-funded releases apiece.",
        )
        if priority == "original":
            real = doc["pairs"]["135/2"]["joint"]["payments"][1]
            control = doc["singles"]["54/2"]["payments"][0]
            assert real == control and real["analyzer"] == [33358336, 2]
            print(
                "135/2, second report = 54/2, sole grant at source index 2.",
                real["analyzer"],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
