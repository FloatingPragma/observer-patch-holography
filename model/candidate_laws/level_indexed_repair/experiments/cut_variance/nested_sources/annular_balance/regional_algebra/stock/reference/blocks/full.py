"""Mount the uniform reference and its three signed control pairs; audit native readings."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import log, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLAN = "e775f6af5a5ddf71bb7d3046462584d3c1af267fe5c957ec17f92aa0a0ab650c"
WS = (7, 13, 15)
REG = run_path(str(HERE / "acquire.py"))


def blocks():
    for v, side in [(0, 0), *((v, t) for v in WS for t in (-1, 1))]:
        counts = [3 + side * REG["sign"](i, v) if side else 1 for i in range(16)]
        slots = [
            i for layer in range(max(counts)) for i, n in enumerate(counts) if layer < n
        ]
        yield dict(w=0, v=v, side=side, settings=slots, receipts=[None] * len(slots))


def audit():
    reader = run_path(str(HERE / "read.py"))
    read = reader["read_gzip"]
    ann = next(p for p in HERE.parents if p.name == "annular_balance")
    fresh = HERE.parents[1] / "parity/fresh"
    original = read(fresh / "books.json.gz")["1525"]
    geo = read(ann.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): item for h, item in geo["sites"].items()}
    rims = list(
        run_path(str(ann.parents[1] / "shared/measure.py"))["rims"](sites, geo["sink"])
    )
    data = read(HERE / "full-books.json.gz")
    assert (
        data["plan"] == PLAN == sha256((HERE / "FULL-PLAN.md").read_bytes()).hexdigest()
    )
    assert data["warm"] == original["warm"] and not data["failures"]
    label, first, classes = {}, {}, {k: {} for k in (3, 4, 5)}
    for digest, raw in data["books"].items():
        assert digest == sha256(REG["canonical"](raw)).hexdigest()
        i = reader["decode_setting"](raw, sites, geo["sink"])
        m, d = divmod(i, 2)
        assert raw == original["arms"][f"{m}/{3 * d}"]["source"]
        label[digest] = i
        first[i] = next(
            (
                sites[0]["priority"][(w & 7) - 3]
                for w in bytes.fromhex(raw.get("0", ""))
                if (w & 7) >= 3
            ),
            None,
        )
        for k in classes:
            classes[k][i] = tuple(raw.get(str(h), "") for h in sorted(rims[k][0]))
    assert sorted(label.values()) == list(range(16))
    expected = {(b["v"], b["side"]): b["settings"] for b in blocks()}
    rows = {}
    for b in data["blocks"]:
        key = b["v"], b["side"]
        slots = [label[d] for d in b["receipts"]]
        assert (
            b["w"] == 0 and key not in rows and slots == b["settings"] == expected[key]
        )
        reader["check_marginals"](slots)
        cnt = Counter(slots)
        for i in range(16):
            assert cnt[i] == (3 + key[1] * reader["parity"](i, key[0]) if key[1] else 1)
        rows[key] = slots
    assert set(rows) == set(expected) and sum(map(len, rows.values())) == 304
    positive = [[sum(first[i] == 5 for i in rows[v, k]) for k in (-1, 1)] for v in WS]
    assert positive == [[28, 26], [26, 28], [24, 30]]
    print("Observer 0 first received from 5, out of 48, minus/plus:", positive)
    for k, parts in classes.items():
        count = Counter(map(parts.get, rows[0, 0]))
        ratios = []
        for v in WS:
            plus, minus = [
                reader["probabilities"](rows[v, s], parts.get) for s in (1, -1)
            ]
            assert all((plus[c] + minus[c]) / 2 == F(n, 16) for c, n in count.items())
            delta = {c: 24 * (plus[c] - minus[c]) for c in count}
            assert (
                all(d.denominator == 1 for d in delta.values())
                and sum(delta.values()) == 0
            )
            ratios.append(prod(F(n) ** (-int(delta[c])) for c, n in count.items()))
        assert (len(count), ratios) == (
            (12, [F(1, 3), F(3, 4), F(3, 4)]) if k == 3 else (16, [1, 1, 1])
        )
        print(
            f"Cut {k}, {len(count)} interior classes, exp(24 S') =",
            ", ".join(map(str, ratios)),
        )
    print(
        f"All 304 slots verified. Conditional inner response ratio {log(3) / log(4 / 3):.9f}."
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mount", action="store_true", help="remount every enrolled slot")
    cli.add_argument("--record", action="store_true", help="record the remount")
    args = cli.parse_args()
    if not __debug__ or (args.record and not args.mount):
        cli.error("Enable assertions and use --mount with --record.")
    if args.mount:
        REG["mount"](
            list(blocks()), "FULL-PLAN.md", PLAN, "full-books.json.gz", args.record
        )
    audit()


if __name__ == "__main__":
    main()
