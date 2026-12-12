"""Predict a third owner's signed reading from the quiet-witness catalogue."""

from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import Struct
import argparse
import gzip
import json
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
LSS = HERE.parents[6] / "large-defect-collider/docs/LSS"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
INDEX = "3ab5fb46dfc9789fe5cb77fadcd2ad258faf16f4cf510b4e75f7800f4ae9600e"
WITNESS = "e89176ff6e682c711c870709cddd1377e6748c17950d23f434ec455cd0ef317d"
LINKS = "c354724a5ed20067e154d991b5177c7294b469d1671de2aa3f98c511d99198ac"


def checked(raw, digest):
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Digest mismatch")
    return raw


def panel():
    root = LSS / "data/observer-readings"
    quiet = json.loads(checked((root / "quiet-witness.json").read_bytes(), WITNESS))
    links = json.loads(checked((root / "footprint-links.json").read_bytes(), LINKS))
    choices = {}
    for d in (quiet, links):
        assert (d["release"], d["run"], d["manifest_sha256"]) == (RELEASE, RUN, PIN)
    for p in quiet["panels"]:
        pair = tuple(sorted(p["contact"][::3]))
        if pair in choices:
            assert choices[pair]["inferred_neutral"] == p["inferred_neutral"]
        else:
            choices[pair] = p
    return choices, links["stations"]


def read(root, index, name, fmt, blocks):
    decoder = Struct(fmt)
    n = index["block"]
    size = decoder.size * n
    assert decoder.size == index["widths"][name]
    with (root / RUN / "material" / name).open("rb") as handle:
        for b in sorted(blocks):
            handle.seek(b * size)
            yield b, decoder, checked(handle.read(size), index["blocks"][name][b])


def rows(root, index, order, *arrays):
    n = index["block"]
    blocks = {}
    for i in order:
        blocks.setdefault(i // n, []).append(i)
    out = {i: [] for i in order}
    for name, fmt in arrays:
        for b, decoder, raw in read(root, index, name, fmt, blocks):
            for i in blocks[b]:
                out[i].append(decoder.unpack_from(raw, i % n * decoder.size))
    return out


def acquire(root, choices):
    spec = json.loads(checked((root / RUN / "manifest.json").read_bytes(), PIN))
    index = json.loads(
        checked((LSS / "data/observer-directory/index.json").read_bytes(), INDEX)
    )
    assert spec["run"] == index["run"] == RUN and index["manifest_sha256"] == PIN
    assert spec["release"] == index["release"] == RELEASE
    blocks = {}
    for pair in choices:
        for key in pair:
            blocks.setdefault(bisect_right(index["first"], key) - 1, []).append(key)
    address = {}
    for b, decoder, raw in read(root, index, "keys.u64", "<Q", blocks):
        keys = {k[0]: j for j, k in enumerate(decoder.iter_unpack(raw))}
        for key in blocks[b]:
            address[key] = b * index["block"] + keys[key]
    signals = rows(root, index, address.values(), ("electric.i8", "8b"))
    assert len(address) == len(choices) * 2
    return index, address, {k: signals[i][0] for k, i in address.items()}


def booked(root):
    choices, stations = panel()
    index, address, sig = acquire(root, choices)
    menu = [(p, k, h) for p in choices for k, h in (p, p[::-1]) if sig[k][7] >= 0]
    origins = {address[k] for _, k, h in menu}
    neighbors = rows(root, index, origins, ("neighbors.u32", "<3I"))
    eligible = []
    for pair, k, h in menu:
        j = neighbors[address[k]][0][sig[k][7]]
        if j == address[h]:
            continue
        eligible.append((pair, k, h, j))
    ids = {j for _, _, _, j in eligible} | {address[x] for p, *_ in eligible for x in p}
    raw = rows(
        root,
        index,
        ids,
        ("keys.u64", "<Q"),
        ("rows.u8", "48B"),
        ("electric.i8", "8b"),
        ("neighbors.u32", "<3I"),
        ("ports.u8", "3B"),
        ("reverse.u8", "3B"),
        ("core-mask.u8", "B"),
    )
    count = Counter()
    verdicts = []
    labels = set()
    for pair, k, h, j in eligible:
        p = choices[pair]
        i = address[k]
        (a,), r, e, n, ports, rev, core = raw[i]
        (c,), s, f, m, q, back, blank = raw[j]
        (b,), t, g, l, u, other, partner = raw[address[h]]
        assert (a, b) == (k, h) and c not in pair
        assert core == blank == partner == (1,) and r[47] == s[47] == t[47] == 1
        x, y = r[3], t[3]
        assert n[x] == address[h] and l[y] == i and rev[x] == y and other[y] == x
        assert r[4 + x] >> 4 == t[4 + y] >> 4 == 1
        lead = [a, x, ports[x], b, y, u[y]]
        assert p["contact"] in (lead, lead[3:] + lead[:3])
        v, w = e[7], f[7]
        assert n[v] == j and m[w] == i and rev[v] == w and back[w] == v
        assert r[4 + v] >> 4 == s[4 + w] >> 4 == 0 and e[v] == f[w] == 0
        (footprint,) = set(stations[str(k)]) & set(stations[str(h)])
        labels.add(footprint)
        count["joined"] += 1
        neutral = p["inferred_neutral"]
        if neutral is None:
            count["unresolved"] += 1
            assert s[1] != 0
            continue
        count["resolved"] += 1
        assert neutral in pair
        if s[1] != 0:
            count["occupied"] += 1
            continue
        assert f[5] == f[6] == 0 and s[0] == 0
        predicted = 0 if neutral == k else 3
        assert [e[3], f[3], e[4], f[4]] == [predicted, -predicted, 0, 0]
        assert e[6] == -predicted and g[6] == predicted - 3
        assert e[x] == -g[y] == e[6] - e[5]
        count["zero" if not predicted else "charged"] += 1
        verdicts.append(
            dict(
                key=p["key"],
                id=footprint,
                birth=lead,
                gate=[a, v, ports[v], c, w, q[w]],
                rows=[i, address[h], j],
                neutral=neutral,
                predict=predicted,
                read=[e[3], f[3]],
                reset=[e[4], f[4]],
            )
        )
    count.update(contacts=len(choices), footprints=len(labels), booked_ends=len(menu))
    return dict(count), verdicts


def replay(trials):
    kernel = LSS / "sphere-field.js"
    checked(
        kernel.read_bytes(),
        "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e",
    )
    checked(
        (LSS / "electric-field.js").read_bytes(),
        "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6",
    )
    with tempfile.NamedTemporaryFile() as batch:
        batch.write(gzip.compress(json.dumps(trials).encode()))
        batch.flush()
        return json.loads(
            subprocess.check_output(
                [
                    "node",
                    HERE.parents[1] / "row_09/quiet_witness/receive.mjs",
                    kernel,
                    batch.name,
                ]
            )
        )


def simulated(cases):
    """One face step after the selected exchange, before returning it."""
    from sympy import Matrix

    packed = LAW / "particles/observer_census/free_field/rest_term/patches.json.gz"
    patches = json.loads(
        gzip.decompress(
            checked(
                packed.read_bytes(),
                "d54b1a7bab02b9399ef7565c875c5d4a51ed5c053f630a875e7ff4cf926a23ad",
            )
        )
    )
    by_pair = {"-".join(map(str, p["ids"][:2])): p for p in patches}
    trials, checks = [], []
    for case in cases:
        pair, pos = case["key"].split("/")
        birth = int(pos)
        p = by_pair[pair]
        taps = p["taps"]
        a, b = case["birth"][::3]
        c = case["gate"][3]
        (gate,) = [i for i, t in enumerate(taps) if set(t[:6:3]) == {a, c}]
        for i, name in [(gate, "gate"), (birth, "birth")]:
            x = case[name]
            assert taps[i][:6] in (x, x[3:] + x[:3])
        assert p["complete"] and taps[birth][8] and not taps[gate][8]
        sources = [i for i, t in enumerate(taps) if t[8]]
        assert all(p["before"][i] in (0, -3) for i in sources)
        meters = [
            i
            for i, t in enumerate(taps)
            if p["right"][i] >= 0 and not any(t[6:8]) and {a, b, c}.isdisjoint(t[:6:3])
        ]

        # A unit oriented write at edge i adds one turn on its left and
        # subtracts one on its right. Only complete faces supply receivers.
        def response(j, i):
            def slope(f):
                return F(
                    2 * ((p["left"][i] == f) - (p["right"][i] == f)),
                    3 * p["corners"][f],
                )

            return slope(p["right"][j]) - slope(p["left"][j])

        cols = sources + [gate]
        matrix = [[response(j, i) for i in cols] for j in meters]
        linear = Matrix(matrix)
        nuisance = linear[:, [r for r, i in enumerate(cols) if i not in (birth, gate)]]
        unrestricted = linear.rank() == nuisance.rank() + 2
        labels = {}
        for choice in product((0, -3), repeat=len(sources)):
            q = choice[sources.index(birth)]
            negative = q == (-3 if taps[birth][0] == a else 0)
            for booked_gate in (False, True):
                e = [0] * len(taps)
                for i, z in zip(sources, choice, strict=True):
                    e[i] = z - p["before"][i]
                if booked_gate and negative:
                    e[gate] = 3 if taps[gate][0] == a else -3
                readings = tuple(
                    sum(k * e[i] for k, i in zip(row, cols, strict=True))
                    for row in matrix
                )
                label = ("sent" if booked_gate else "held") if negative else "neutral"
                assert labels.setdefault(readings, label) == label
                if (
                    e[:gate] + e[gate + 1 :] == p["e"][:gate] + p["e"][gate + 1 :]
                    and booked_gate
                ):
                    assert negative == bool(case["predict"])
                    assert abs(e[gate]) == case["predict"]
                    trials.append({**p, "e": e})
                    checks.append((meters, readings))
                    case["simulation"] = dict(
                        accepted=label,
                        gate=gate,
                        other_strict=len(sources) - 1,
                        meters=len(meters),
                        unrestricted=unrestricted,
                        choices=2 ** len(cols),
                    )
                    if pair == "6570457-6570458":
                        case["example"] = [
                            [j, taps[j][:6], str(readings[meters.index(j)])]
                            for j in (1, 8)
                        ]
                        for j in (1, 8):
                            assert all(
                                response(j, i) == 0 for i in sources if i != birth
                            )
    assert len(checks) == len(cases)
    for (meters, readings), actual in zip(checks, replay(trials), strict=True):
        assert tuple(F(actual[str(i)]) for i in meters) == readings


def run(root):
    counts, cases = booked(root)
    simulated(cases)
    counts["linear"] = sum(r["simulation"]["unrestricted"] for r in cases)
    counts["linear_charged"] = sum(
        r["simulation"]["unrestricted"] and bool(r["predict"]) for r in cases
    )
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        index_sha256=INDEX,
        witness_sha256=WITNESS,
        footprints_sha256=LINKS,
        units="e/3",
        counts=counts,
        cases=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    target = HERE / "crosscheck.json"
    raw = json.dumps(result, indent=2) + "\n"
    if args.write:
        target.write_text(raw)
    assert target.read_text() == raw
    print(result["counts"])
