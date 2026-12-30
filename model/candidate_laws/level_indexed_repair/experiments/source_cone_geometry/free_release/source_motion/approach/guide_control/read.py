"""Compare the fork's full word, independently measured source bids, and the exit hit."""

from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
RAY, M = BASE["RAY"], BASE["M"]
load = M["load"]


def stages(records, caller, target, chart):
    """Every guide ticket reaches its named payee; only the target can forward."""
    paths = []
    for record in records:
        assert record["sent"] == caller and record["grants"] in (1, 2)
        offer = M["flight"](caller, record["offer"], chart)
        path = M["flight"](caller, record["words"], chart)
        assert len(offer) == 2 and path[:2] == offer
        assert path[1] == target if record is records[-1] else path[1] != target
        assert len(path) in (2, 3) and (len(path) == 2 or path[1] == target)
        if record["caught"] is not None:
            assert path[-1] == record["caught"]
        else:
            assert len(path) == 2 and path[1] == target
        paths.append(path)
    assert 1 <= len(paths) <= 3
    return paths


def source(witness, c, occupied, chart):
    caller = witness["caller"]
    assert caller == chart[str(c)]["incoming"][0]
    first, second = witness["stages"]
    p, q = (stages(s, caller, c, chart)[-1] for s in (first, second))
    assert len(p) == 2 + occupied and len(q) == 3
    words = [bytes.fromhex(s[-1]["words"][str(c)]) for s in (first, second)]
    assert len(words[0]) == 1 + occupied and len(words[1]) == 2
    # The new distinguishing comparison is decided at C's second positive
    # incoming receipt. Do not use elapsed time or silence as a reading.
    assert words[0][0] % 8 >= 3 and words[0][0] >> 3 & 8
    assert words[1][0] % 8 >= 3 and words[1][0] >> 3 & 16
    if occupied:
        assert words[0][1] % 8 < 3
    return (p[-1] if occupied else q[-1]) % 10**6


def geometry(panel, chart):
    c, p, y, z = panel["members"]
    local = panel["local"]
    for words in [panel["zero"], *panel["columns"].values()]:
        RAY["certify_column"](words, chart)

    def keep(words):
        return {j: words.get(j, "") for j in local}

    priced = {
        "local": local,
        "blank": keep(panel["zero"]),
        "columns": {"96": {j: keep(b) for j, b in panel["columns"].items()}},
    }
    ds = RAY["CAL"](priced, panel["members"], chart)[96]

    def dot(a, b):
        return (ds[y, a] + ds[y, b] - ds[a, b]) / 2

    def perp(a, b):
        return dot(a, b) - dot(a, p) * dot(b, p) / dot(p, p)

    assert perp(c, c) * perp(z, z) - perp(c, z) ** 2 > 0 and perp(c, z) > 0
    value = perp(c, z) ** 2 / (perp(c, c) * dot(z, z))
    return ds, value


def inspect(box, old, extra, rulers):
    chart = box["roster"]
    b, c = box["sources"]
    histories = {}
    shapes = {}
    raw = {}
    neighbours = set()
    for opening, data in box["trials"].items():
        assert data["formation"] == old["trials"][opening]["formation"]
        extra_src = data["continuation"]
        if opening == "C3":
            restored = extra_src["replenished"]
            retired = extra_src["retired"]
            assert (
                restored["site"] == retired["site"] == c
                and restored["units"] == retired["units"] == 1
            )
            assert [len(x) - 1 for x in retired["bids"]] == [2, 2]
            assert restored["bids"] == data["opening_bids"]
        for label, cases in extra_src["cases"].items():
            occ = label not in ("blank", "withdrawn")
            wake = opening == "C3"
            for h, case in cases.items():
                y = case["y"]
                caller = case["guide"]
                forkword = bytes.fromhex(data["formation"].get(str(y), ""))
                before = (0, 0) if not wake else (1, 1)
                assert len(forkword) == sum(before)
                formed = bytes.fromhex(box["trials"]["C3"]["formation"][str(y)])
                assert caller == chart[str(y)]["incoming"][formed[0] % 8 - 3]
                named = {}
                for mode in ("C3", "blank", "direct"):
                    archived = old["trials"][mode]["continuation"][h]
                    named[mode] = RAY["path"](int(h), archived["cut"], chart)
                    assert y == named[mode][-2]
                p, z0, z1 = named["blank"][-3], named["blank"][-1], named["C3"][-1]
                assert (
                    named["blank"] == named["direct"]
                    and named["blank"][:-1] == named["C3"][:-1]
                )
                route_order = (z0, z1, p)
                for i, trial in enumerate(case["trials"]):
                    flight = trial["flight"]
                    book = flight["words"]
                    route = RAY["path"](int(h), book, chart)
                    assert route == named["blank"][:-1] + [
                        route_order[(i + int(wake)) % 3]
                    ]
                    amount, quote = trial["fork_offer"]
                    assert amount == 1 and M["flight"](y, quote, chart) == [
                        y,
                        route[-1],
                    ]
                    assert not ({str(b), str(c)} & book.keys())
                    assert flight["bids"] == trial["opening_bids"]
                    for site, bids, n in zip(
                        (b, c), flight["bids"], (2, 2 - occ), strict=True
                    ):
                        assert M["bid"](site, bids, chart)[0] == n
                    if i == 0:
                        assert book == old["trials"][opening]["continuation"][h]["cut"]
                    assert flight["fork_start"] == [k + i for k in before]
                    assert flight["fork_end"] == [k + 1 for k in flight["fork_start"]]
                    whole = forkword + bytes.fromhex(book[str(y)])
                    assert len(whole) == sum(flight["fork_end"])
                    histories[label, h, i] = whole
                    raw[label, h, i] = book
                    aux = extra[label][h][i]
                    if i < 2:
                        dest = source(aux["source_contact"], c, occ, extra["roster"])
                        assert dest == (788060 if wake else 788038)
                        neighbours.add((occ, wake, dest))
                    if i == 0:
                        shams = aux["held_guides"]
                        held = []
                        for ctl, control in shams.items():
                            payments = control["stages"]
                            chain = stages(payments, caller, y, extra["roster"])
                            assert control["bids"] == control["flight"]["bids"]
                            assert [len(q) - 1 for q in control["bids"]] == [2, 2 - occ]
                            shot = control["flight"]["words"]
                            actual = RAY["path"](int(h), shot, extra["roster"])
                            predicts = route_order[
                                (int(wake) + int(ctl == "original_tags")) % 3
                            ]
                            assert actual == route[:-1] + [predicts]
                            assert len(chain[-1]) == 2 + int(ctl == "original_tags")
                            held.append(
                                [
                                    (r["grants"], s[1])
                                    for r, s in zip(payments, chain, strict=True)
                                ]
                            )
                        assert held[0] == held[1]
                    if "ruler" in rulers[label][h][i]:
                        meter = rulers[label][h][i]["ruler"]
                        assert meter["members"] == [c, p, y, route[-1]]
                        assert (
                            meter["pad"]
                            == old["trials"][opening]["continuation"][h]["pad"]
                        )
                        shapes[label, int(h) % 10**6, i] = geometry(
                            meter, rulers["roster"]
                        )
                    if i < len(case["stages"]):
                        g = case["stages"][i]
                        chain = stages(g, caller, y, chart)
                        assert len(chain[-1]) == 3
                        if not i:
                            assert [
                                (r["grants"], s[1])
                                for r, s in zip(g, chain, strict=True)
                            ] == held[0]
                        for r in g:
                            forkword += bytes.fromhex(r["words"].get(str(y), ""))
    assert len(neighbours) == 4
    for h in box["trials"]["blank"]["continuation"]["cases"]["blank"]:
        assert (
            histories["blank", h, 1]
            == histories["direct", h, 1]
            == histories["C3", h, 0]
        )
        assert histories["C3", h, 2] != histories["blank", h, 0]
        assert raw["refilled", h, 0] == raw["C3", h, 0]
        assert raw["blank", h, 1] == raw["C3", h, 0]
        assert raw["C3", h, 2] != raw["blank", h, 0]
        for i in range(4):
            assert raw["withdrawn", h, i] == raw["C3", h, i]
            assert raw["direct", h, i] == raw["blank", h, i]
        print(
            "emitter",
            int(h) % 10**6,
            "matched complete fork word",
            histories["blank", h, 1].hex(),
            "also entire original free science cut?",
            raw["blank", h, 1] == raw["C3", h, 0],
        )
    for h in (788132, 15):
        for src, i, reference in (("blank", 1, "C3"), ("C3", 2, "blank")):
            ds, now = shapes[src, h, i]
            base, old_shape = shapes[reference, h, 0]
            assert ds != base and now != old_shape
            print(
                "emitter",
                h,
                src,
                i,
                "actual source-transverse direction cosine",
                f"{sqrt(now):.8f}",
                "reference",
                f"{sqrt(old_shape):.8f}",
                "identical six distances",
                ds == base,
            )
    return shapes


def main():
    books, extra, rulers = (
        load(HERE / f) for f in ("books.json.gz", "controls.json.gz", "rulers.json.gz")
    )
    prior = load(HERE.parent / "books.json.gz")
    out = [inspect(box, prior[w], extra[w], rulers[w]) for w, box in books.items()]
    assert out[0] == out[1]
    assert books["14"]["trials"] == books["18"]["trials"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
