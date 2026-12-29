"""Read bilateral first arrivals from local notebooks and matched source controls."""

from collections import deque
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
BITS = (1, 2, 4, 8, 16)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def exposure(result, row, bit):
    on = bytes.fromhex(row["raw"])
    off = bytes.fromhex(result["controls"][str(bit)][f"{row['name']}/{len(on)}"])
    assert off == bytes(w & ~(bit << 3) for w in on)
    return on, off


def clock(words, idx):
    credits = sum(3 <= (w & 7) < 6 for w in words[: idx + 1])
    return credits, idx + 1 - credits


def contact(row, w):
    k = w & 7
    assert k < 6
    return (row["name"], row["out"][k]) if k < 3 else (row["in"][k - 3], row["name"])


def motif(result, rows):
    j, a, b = rows
    J, A, B = (p["name"] for p in rows)
    assert len({J, A, B}) == 3
    pages = [bytes.fromhex(p["raw"]) for p in rows]
    tails = [w[p["cut"] :] for w, p in zip(pages, rows, strict=True)]
    assert list(map(len, tails)) == [4, 2, 2]
    expected = [(J, A), (A, J), (J, B), (B, J)]
    assert [contact(j, w) for w in tails[0]] == expected
    news = []
    for n, p in enumerate((a, b)):
        t = tails[n + 1]
        assert [contact(p, w) for w in t] == expected[2 * n : 2 * n + 2]
        assert [w >> 3 for w in t] == [w >> 3 for w in tails[0][2 * n : 2 * n + 2]]
        offset = p["cut"]
        for bit in BITS:
            on, off = exposure(result, p, bit)
            jun, joff = exposure(result, j, bit)
            if p["name"] == result["sources"][BITS.index(bit)]:
                continue
            if on[:offset] != off[:offset] or not t[0] & (bit << 3):
                continue
            assert on[offset] != off[offset] and on[offset + 1] != off[offset + 1]
            i = j["cut"] + 2 * n
            assert jun[i : i + 2] != joff[i : i + 2]
            assert (off[offset] >> 3, off[offset + 1] >> 3) == (
                joff[i] >> 3,
                joff[i + 1] >> 3,
            )
            news.append(
                (n, bit, p["name"], clock(on, offset)[0], clock(on, offset + 1)[1])
            )
    return news


def chain(result):
    data = result["chain"]
    bit = data["bit"]
    path, pages = data["path"], data["pages"]
    assert path == [p["name"] for p in pages] and len(path) == len(set(path))
    assert path[0] == result["sources"][BITS.index(bit)]
    legs = []
    first = [None]
    for p, q in zip(pages, pages[1:]):
        sent, quiet = exposure(result, p, bit)
        got, off = exposure(result, q, bit)
        receive = next(
            i for i, (a, b) in enumerate(zip(got, off, strict=True)) if a != b
        )
        assert got[:receive] == off[:receive] and got[receive] & 7 >= 3
        assert contact(q, got[receive]) == (p["name"], q["name"])
        slot = got[receive] & 7
        number = sum((w & 7) == slot for w in got[:receive])
        side = p["out"].index(q["name"])
        issue = [i for i, w in enumerate(sent) if w & 7 == side][number]
        assert sent[issue] >> 3 == got[receive] >> 3
        assert quiet[issue] >> 3 == off[receive] >> 3 and sent[issue] != quiet[issue]
        clean = True
        if first[-1] is not None:
            assert first[-1] < issue
            clean = not any(
                w & (bit << 3) and w & 7 >= 3 for w in sent[first[-1] + 1 : issue]
            )
        legs.append(
            (p["name"], q["name"], clock(sent, issue)[1], clock(got, receive)[0], clean)
        )
        first.append(receive)
    return legs


def working_chart(sources):
    """Decode only home names and adjacency from the checksum-pinned domain."""
    study = run_path(
        str(HERE.parents[4] / "families/face_returns/bounded_charge/profile.py")
    )
    raw = study["array_bytes"]
    assert sha256(study["PATCH"].read_bytes()).hexdigest() == study["DIGEST"]
    with ZipFile(study["PATCH"]) as archive:
        encoded = raw(archive, "homes", "<U123", (3226,)).decode("utf-32le")
        homes = [
            int(encoded[i : i + 123].rstrip("\0")) for i in range(0, len(encoded), 123)
        ]
        near = list(iter_unpack("<iii", raw(archive, "near", "<i4", (3227, 3))))
    protected = {0, near[0][1]} | {homes.index(int(s) // 2) for s in sources}
    indices = {i for i in range(len(homes)) if i % 257 != 139 or i in protected}
    return {
        str(2 * homes[i] + lane): [
            str(2 * homes[j] + 1 - lane) for j in near[i] if j in indices
        ]
        for lane in (0, 1)
        for i in indices
    }


def timed_returns(row):
    chart = working_chart(row["sources"])
    assert len(chart) == 6426
    timing = row["timing"]
    marks = {}
    for bit, s in zip(BITS, row["sources"], strict=True):
        phase = int(s) % 2
        increments = bytes.fromhex(timing["increments"][s])
        assert increments[phase] == 3 and not any(increments[:phase])
        w = timing["sourceFirst"][s]
        assert w & 7 < 3 and w >> 3 == bit
        depth = {s: 0}
        pending = deque([s])
        while pending:
            u = pending.popleft()
            for v in chart[u]:
                if v not in depth:
                    depth[v] = depth[u] + 1
                    pending.append(v)
        assert len(depth) == len(chart)
        marks[bit] = (depth, phase)
    joined = []
    for k, end in timing["ends"].items():
        pages = row["examples"][k]
        for i, p in enumerate(pages):
            lens = bytes.fromhex(timing["increments"][p["name"]])
            assert sum(lens[: end - 4]) == p["cut"] and sum(lens[:end]) == len(
                bytes.fromhex(p["raw"])
            )
            assert list(lens[end - 4 : end]) == (
                [1, 1, 1, 1] if i == 0 else [1, 1, 0, 0] if i == 1 else [0, 0, 1, 1]
            )
        for n, bit, u, credit, issue in motif(row, pages):
            d, phase = marks[bit]
            bound = d[u] + phase
            actual = end - 3 + 2 * n
            assert actual >= bound and (actual - bound) % 2 == 0
            joined.append(
                (int(k.rsplit("/", 1)[1]), "AB"[n], bit, u, credit, actual, bound)
            )
    return sorted(joined)


def sphere_distances(row, joined):
    """Exact shortest paths using every physical contact, including inactive ones."""
    peers = run_path(str(HERE.parents[4] / "photon/path_parity/read.py"))["peers"]
    chart = working_chart(row["sources"])
    assert all(
        set(map(int, neighbours)) <= set(peers(int(u)))
        for u, neighbours in chart.items()
    )
    distances = {}
    for bit, source in zip(BITS, row["sources"], strict=True):
        sites = {int(site) for _, _, b, site, *_ in joined if b == bit}
        start = int(source)
        depth = {start: 0}
        wave = {start}
        working_limit = max(
            bound - start % 2 for _, _, b, _, _, _, bound in joined if b == bit
        )
        for step in range(1, working_limit + 1):
            wave = {v for u in wave for v in peers(u)} - depth.keys()
            depth.update(dict.fromkeys(wave, step))
            if sites <= depth.keys():
                break
        assert sites <= depth.keys()
        distances.update({(bit, str(site)): depth[site] for site in sites})
    return distances


def run(*, show_timing=False):
    data = load(HERE / "books.json.gz")
    census = load(HERE.parent / "books.json.gz")
    for level, row in data.items():
        base = census[level]
        assert row["issues"] == base["issues"]
        assert row["sources"] == [str(2 * int(h) + s) for h, s in base["sources"]]
        assert row["receivers"] == [base["working"] - 1] * len(BITS)
        for kind, c in row["windows"].items():
            assert c["windows"] == base["counts"][kind]
            counts = [[0] * len(BITS) for _ in range(2)]
            tally = 0
            for k, pages in row["examples"].items():
                if not k.startswith(kind + "/"):
                    continue
                news = motif(row, pages)
                assert bool(news) == ("/new/" in k)
                tally += int(bool(news))
                for n, bit, station, receipt, issue in news:
                    counts[n][BITS.index(bit)] += 1
            assert (tally, *counts) == (c["new"], c["A"], c["B"])
        legs = chain(row)
        print(
            f"Level {level}: {row['windows']['local']['new']}/{base['counts']['local']} "
            f"new-label passages, {len(legs)} successive first-time receivers for bit "
            f"{row['chain']['bit']}, {sum(e[4] for e in legs)} legs with no intervening marked input at the payer."
        )
        if level == "202":
            joined = timed_returns(row)
            full = sphere_distances(row, joined)
            shortcuts, whole_first = [], []
            for win, end, bit, site, credit, actual, bound in joined:
                lane = int(row["sources"][BITS.index(bit)]) % 2
                d = full[bit, site]
                assert d + lane <= bound <= actual
                if d + lane < bound:
                    shortcuts.append((win, end, bit, d, bound - lane))
                if d + lane == actual:
                    whole_first.append((win, end, bit, credit, d))
            assert len(joined) == 22 and shortcuts == [(3, "A", 1, 79, 81)]
            assert whole_first == [(8, "A", 2, 45, 95)]
            print(
                "Whole-sphere adjacency: 21/22 depths agree; passage 8 reaches the 95-contact global bound."
            )
            tight = [x for x in joined if x[-2] == x[-1]]
            print(
                "Earliest paid arrivals among new-label return events:",
                len(tight),
                "/",
                len(joined),
                "in",
                len({x[0] for x in tight}),
                "passages.",
            )
            print(
                "Window, endpoint, bit, register, receipt, arrival service, lower bound:",
                joined[0],
            )
            if show_timing:
                print(
                    "window endpoint bit register local_credit lane working_depth sphere_depth earliest_working actual"
                )
                for win, end, bit, site, credit, actual, bound in joined:
                    lane = int(row["sources"][BITS.index(bit)]) % 2
                    print(
                        win,
                        end,
                        bit,
                        site,
                        credit,
                        lane,
                        bound - lane,
                        full[bit, site],
                        bound,
                        actual,
                    )
            runs = [[]]
            for leg in legs:
                if not leg[4] and runs[-1]:
                    runs.append([])
                runs[-1].append(leg)
            witness = max(runs, key=len)
            assert len(witness) == 44 and all(leg[4] for leg in witness[1:])
            print(
                "First-time relays with no other marked receipt at an interior station:",
                len(witness),
                witness[0][:4],
                witness[-1][:4],
            )
            print(
                "First new-label passage:", motif(row, row["examples"]["local/new/1"])
            )
            print("First / final chain tickets:", legs[0], legs[-1])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--timing"]):
        raise SystemExit("Enable assertions. Use --timing to list all joined arrivals.")
    run(show_timing=bool(sys.argv[1:]))
