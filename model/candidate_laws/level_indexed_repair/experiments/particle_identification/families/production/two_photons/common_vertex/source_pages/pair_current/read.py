"""Check common-inlet direction and transported pair-page provenance independently."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
pair = run_path(str(HERE.parent / "read.py"))
guide = run_path(str(HERE.parents[1] / "shared_analyzer/read.py"))
A, B, INLET = (guide[k] for k in ("A", "B", "INLET"))
load = guide["load"]


def settings():
    for i, drive in product((2, 3), ("out", "in", "zero")):
        for guard in ("source", "relay", "analyzer", "none"):
            yield guard, "joint", i, drive, "stopped"
        for mode in ("free", "bypass"):
            yield "source", "joint", i, drive, mode
        yield "source", "blank", i, drive, "local"
        for order in ("ab", "ba"):
            yield "source", order, i, drive, "stopped"


def difference(later, earlier):
    assert earlier.keys() <= later.keys()
    out = {}
    for u, end in later.items():
        start = earlier.get(u, "")
        assert end.startswith(start)
        if len(end) > len(start):
            out[u] = end[len(start) :]
    return out


def bare(words):
    return {u: bytes(x % 8 for x in bytes.fromhex(w)).hex() for u, w in words.items()}


def book(early, late):
    return {u: early.get(u, "") + late.get(u, "") for u in early.keys() | late.keys()}


def origins(words, chart, flags):
    # Recover each locally written page and its subsequent first copies solely
    # from paired, tagged tickets and the receiving order at each home.
    local = {int(u): bytes.fromhex(v) for u, v in words.items()}
    mask = defaultdict(int, flags)
    pages, packets = {}, {}
    read = Counter()
    credits, issues, receipts = Counter(), Counter(), Counter()
    todo = sum(map(len, local.values()))
    while todo:
        before = todo
        for u, tape in local.items():
            while read[u] < len(tape):
                tag, op = divmod(tape[read[u]], 8)
                assert op < 6
                if op < 3:
                    v = chart[str(u)][0][op]
                    assert tag == mask[u] and v in local
                    packets[u, v, issues[u, v]] = (tag, pages.get(u))
                    issues[u, v] += 1
                else:
                    v = chart[str(u)][1][op - 3]
                    key = v, u, receipts[v, u]
                    if key not in packets:
                        break
                    ink, page = packets[key]
                    assert ink == tag
                    credits[u] += 1
                    union = mask[u] | ink
                    if mask[u] != union == 3:
                        assert u not in pages
                        pages[u] = [u, credits[u]]
                    mask[u] = union
                    if page is not None:
                        pages.setdefault(u, page)
                    receipts[v, u] += 1
                todo -= 1
                read[u] += 1
        assert before > todo, "Transfer cannot be paired"
    assert issues == receipts
    return {str(k): v for k, v in pages.items()}


def check():
    old = load(HERE.parents[1] / "shared_analyzer/releases.json.gz")
    originals = load(guide["VERTEX"]["standard"]["PAIRED"] / "books.json.gz")
    sites = originals["sites"]
    paths = old["paths"]
    weights = guide["VERTEX"]["signed"]["effective_meter"](sites[:12])
    assert (weights[8], weights[9]) == (1, -1)
    controls = load(HERE.parents[1] / "controls.json.gz")["15/1"][0]
    data = load(HERE / "books.json.gz")["runs"]
    assert len(data) == 2 * len(list(settings()))
    remote = {}
    for reverse in (0, 1):
        old_pages = load(
            HERE.parent / ("held.json.gz" if reverse else "books.json.gz")
        )["15/1"]
        chart = dict(old["chart"])
        if reverse:
            for u in sites[:6]:
                out, inc = chart[str(u)]
                chart[str(u)] = [out, list(reversed(inc))]
        for guard, order, index, drive, mode in settings():
            row = data[f"{reverse}/{guard}/{order}/{index}/{drive}/{mode}"]
            labels = {
                "source": sites[6:12],
                "relay": [path[1] for path in paths],
                "analyzer": [A],
                "none": [],
            }[guard]
            flags = {sites[1]: 1, sites[4]: 2} | {u: 4 for u in labels}
            source = row["source"]
            full = book(book(source, row["drive"]), row["flight"])
            assert origins(source, chart, flags) == row["source_pages"]
            assert origins(full, chart, flags) == row["pages"]
            stamp = row["pages"].get(str(A))
            if order == "blank":
                assert not source and not row["source_pages"]
            elif mode == "free":
                # The vertex cut precedes the catcher arrivals. Ring priority
                # changes receipt opcodes but preserves their measured payers.
                original = old_pages["4/joint"]
                for u, w in source.items():
                    assert original[str(sites.index(int(u)))][0].startswith(w)
                z = controls["worker"]
                slot = str(sites[z])
                assert len(bytes.fromhex(source[slot])) == len(
                    bytes.fromhex(controls["prefix"][str(z)])
                )
                at = [x % 8 for x in bytes.fromhex(source[slot])]
                assert 1 + sum(1 if op >= 3 else -1 for op in at) == 3
            elif guard == "source":
                for i, (w, page) in old_pages[f"4/{order}"].items():
                    u = str(sites[int(i)])
                    assert source[u] == w
                    saved = None if page is None else [sites[page[0]], page[1]]
                    assert row["source_pages"].get(u) == saved
            field = {"in": [B, A], "out": [A, B], "zero": []}[drive]
            assert bare(row["drive"]) == guide["tickets"](field, chart)
            path = paths[index]
            extension = {
                "in": [B, guide["D"]],
                "out": [guide["C"]],
                "zero": [B, A, guide["C"]],
            }[drive]
            directed = guide["tickets"](
                (path[1:] if mode == "bypass" else path) + extension, chart
            )
            if mode == "free":
                complete_science = {
                    str(sites[int(u)]): v[0] for u, v in old_pages["4/joint"].items()
                }
                assert bare(book(source, row["flight"])) == book(
                    bare(complete_science), directed
                )
            else:
                assert bare(row["flight"]) == directed
            *attempts, paid = row["partner"]
            assert attempts == [{"books": {}, "status": 8}] * (
                2 if order == "blank" else 1
            )
            assert paid["status"] == 0
            other = sites[6 + 5 - index]
            local = bare(paid["books"])
            assert local == guide["tickets"](
                [other, chart[str(other)][0][bytes.fromhex(local[str(other)])[0]]],
                chart,
            )
            if (
                order == "blank"
                or mode == "bypass"
                or (order in ("ab", "ba") and index == 3)
            ):
                assert stamp is None
            elif guard == "source":
                assert stamp == [sites[index], 2]
            elif guard == "relay":
                assert stamp == [sites[index + 6], 1]
            elif guard == "analyzer":
                assert stamp == [INLET, 1]
            else:
                assert stamp == [A, 2 if drive == "in" else 1]
            if guard == "source" and order == "joint":
                assert all(
                    row["pages"][str(sites[6 + j])] == [sites[j], 2] for j in (2, 3)
                )
                if mode != "bypass":
                    viewed = row["flight"][str(A)]
                    assert remote.setdefault((reverse, drive), viewed) == viewed
                    assert (
                        viewed
                        == {"in": "3b3a", "out": "3b38", "zero": "3b3a3d38"}[drive]
                    )
                    assert row["source_pages"].get(str(A)) is None
                    assert (
                        row["drive"].get(str(A), "")
                        == {"in": "05", "out": "02", "zero": ""}[drive]
                    )
    print(
        len(data),
        "matched continuations; the two certified feeder pages reach the shared analyzer.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
