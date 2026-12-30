"""Verify every source-first terminal bin against independent probe-first books."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "readout.py"))
DOSES = (1, 8, 32, 128, 512)


def exit_counts(bins):
    return Counter({k: n for k, n in bins.items() if k.startswith("exit/")})


def books(shot):
    return {u: bytes.fromhex(v) for u, v in shot[3].items()}


def verify_counts(together, first, second):
    combined, a, b = map(books, (together, first, second))
    changed = 0
    for u in a.keys() | b.keys() | combined.keys():
        old = a.get(u, b"") + b.get(u, b"")
        new = combined.get(u, b"")
        # Fixed cyclic doors, actual starting phase, all door ordinals and every
        # incoming peer's tally. Ordered incoming books can differ across arms.
        assert new.translate(None, b"\x03\x04\x05") == old.translate(
            None, b"\x03\x04\x05"
        )
        assert all(new.count(k) == old.count(k) for k in (3, 4, 5))
        changed += new != old
    return changed


def main():
    frozen = json.loads((HERE / "forecast.json").read_text())
    calibration, held = [READ["archive"](name) for name in ("calibration", "held")]
    panels = {f"{level}/{seed}" for level in (2, 3, 202) for seed in (1477, 2026)}
    assert set(calibration) == set(held) == set(frozen) == panels
    stats = {n: Counter() for n in DOSES}
    totals = {n: Counter() for n in DOSES}
    examples = []
    split_info = None
    moved = {}
    reorder = 0
    for key in sorted(panels):
        panel, actual, pred = calibration[key], held[key], frozen[key]
        sites = READ["roster"](panel)
        sink = panel["sink"]
        src = panel["src"]
        buyers = panel["buyers"]
        assert src == [0, min(sites[0][0])] and len(set([*src, *buyers])) == 4
        layer = {0}
        seen = set(layer)
        enrolled = []
        for depth in range(1, 4):
            layer = {
                v for u in layer for v in sites[u][0] if v != sink and v not in seen
            }
            seen.update(layer)
            if depth >= 2:
                enrolled.append(min(layer))
        assert enrolled == buyers
        labels = {f"{b}/{n}" for b in buyers for n in DOSES}
        assert set(pred) == labels and set(panel) == labels | {
            "src",
            "buyers",
            "sink",
            "roster",
        }
        assert set(actual) == labels | {"opening", "controls"} | (
            {"split"} if key == "202/2026" else set()
        )
        assert len(actual["opening"]) == len(actual["controls"]) == 2
        fresh = {}
        for s, opening, test in zip(
            src, actual["opening"], actual["controls"], strict=True
        ):
            assert opening == [s, 1, 0, {}] and test[:3] == [s, 1, 0]
            holes, clock, terminal = READ["receipt"](sites, sink, opening, set(src), {})
            assert holes == set(src) - {s} and terminal == {f"home/{s}": 1}
            final, _, hits = READ["receipt"](sites, sink, test, holes, clock)
            own = bytes.fromhex(test[3][str(s)])
            assert own and own[0] < 3 and s not in final and hits.total() == 1
            fresh[s] = (holes, clock)
        for buyer in buyers:
            for n in DOSES:
                name = f"{buyer}/{n}"
                blank, *post = panel[name]
                assert blank[:3] == [buyer, n, 0]
                vacancies, versions, ordinary = READ["receipt"](
                    sites, sink, blank, set(src), {}
                )
                exterior = exit_counts(ordinary)
                values = []
                for s, reverse, science, box in zip(
                    src, post, actual[name], pred[name], strict=True
                ):
                    assert reverse[:2] == [s, 1] and science[:3] == [buyer, n, 0]
                    final0, cut0, single = READ["receipt"](
                        sites, sink, reverse, vacancies, versions
                    )
                    final1, cut1, hits = READ["receipt"](
                        sites, sink, science, *fresh[s]
                    )
                    assert final1 == final0
                    assert all(
                        cut0.get(u, 0) == cut1.get(u, 0)
                        for u in cut0.keys() | cut1.keys()
                    )
                    assert (
                        len(single) == 1
                        and single.total() == 1
                        and next(iter(single)) == box["extra"]
                    )
                    predicted = ordinary + single
                    predicted[f"home/{s}"] -= 1
                    assert all(v >= 0 for v in predicted.values())
                    assert (
                        hits == +predicted == Counter(box["expected"])
                        and hits.total() == n
                    )
                    reorder += verify_counts(science, blank, reverse) > 0
                    out = exit_counts(hits)
                    assert out == exterior + exit_counts(single)
                    stats[n]["forecasts"] += 1
                    stats[n]["all bins changed"] += hits != ordinary
                    stats[n]["one more escape vs blank"] += (
                        out.total() != exterior.total()
                    )
                    totals[n][out.total()] += 1
                    values.append(out)
                    if key == "202/2026" and buyer == buyers[0] and n in (1, 512):
                        examples.append(
                            (
                                buyer,
                                n,
                                s,
                                dict(+single),
                                dict(ordinary - exterior),
                                dict(hits - out),
                                exterior.total(),
                                out.total(),
                            )
                        )
                a, b = values
                if a != b:
                    moved[key, buyer, n] = (dict(a - b), dict(b - a))
                assert sum((a - b).values()) <= 1 and sum((b - a).values()) <= 1
                stats[n]["position comparisons"] += 1
                stats[n]["changed exterior bins by position"] += a != b
                stats[n]["changed total escapes by position"] += a.total() != b.total()
        if key == "202/2026":
            a, b = actual["split"]
            buyer = buyers[0]
            assert a[:3] == [buyer, 128, 0] and b[:2] == [buyer, 384]
            assert a == actual[f"{buyer}/128"][0]
            h, c, x = READ["receipt"](sites, sink, a, *fresh[src[0]])
            h, c, y = READ["receipt"](sites, sink, b, h, c)
            full = actual[f"{buyer}/512"][0]
            h0, c0, z = READ["receipt"](sites, sink, full, *fresh[src[0]])
            assert (
                h == h0
                and x + y == z
                and all(c.get(u, 0) == c0.get(u, 0) for u in c0.keys() | c.keys())
            )
            split_info = (
                buyer,
                b[2],
                exit_counts(x).total(),
                exit_counts(y).total(),
                verify_counts(full, a, b),
            )
    assert sum(v["forecasts"] for v in stats.values()) == 120 and split_info
    assert moved == {
        ("2/2026", 2, 32): ({"exit/275/1": 1}, {"exit/276/1": 1}),
        ("3/1477", 25, 32): ({"exit/1311/0": 1}, {"exit/273/1": 1}),
        ("202/2026", 8, 32): ({"exit/884/1": 1}, {"exit/1424/2": 1}),
    }
    assert split_info == (8, 640, 127, 384, 3399) and reorder == 96
    print("Numbered exits distinguishing source positions:", moved)
    for n in DOSES:
        assert totals[n] == Counter({n - 1: 24})
        assert stats[n]["all bins changed"] == (12 if n == 1 else 24)
        assert stats[n]["one more escape vs blank"] == (0 if n == 1 else 24)
        assert stats[n]["changed total escapes by position"] == 0
        assert stats[n]["changed exterior bins by position"] == (3 if n == 32 else 0)
        assert stats[n]["forecasts"] == 24 and stats[n]["position comparisons"] == 12
        print(
            f"N={n}: {dict(stats[n])}; exterior totals (escapes: number of arms) {dict(totals[n])}"
        )
    print(
        "Level 202/2026: buyer, N, source, post-blank one-grant bin, blank captures, treated captures, blank/treated escapes"
    )
    for r in examples:
        print(r)
    print(
        "Split control (buyer, second funding version, first escapes, remaining escapes, reordered local books):",
        split_info,
    )
    print("Cases with ordered words differing despite equal per-door totals:", reorder)
    return stats, totals, examples, split_info


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
