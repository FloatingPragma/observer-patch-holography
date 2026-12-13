"""Read natural strict and quiet receipts, then release a separate sharp v4 copy."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector


FILES = (
    ("keys.u64", "<u8", 1),
    ("rows.u8", "u1", 48),
    ("electric.i8", "i1", 8),
    ("neighbors.u32", "<u4", 3),
    ("ports.u8", "u1", 3),
    ("reverse.u8", "u1", 3),
    ("core-mask.u8", "u1", 1),
)


def read_rows(run, n):
    result = []
    for name, kind, width in FILES:
        path = run / "material" / name
        if path.stat().st_size != n * width * np.dtype(kind).itemsize:
            raise ValueError(f"Wrong row count in {name}")
        result.append(np.memmap(path, mode="r", dtype=kind, shape=(n, width)))
    return result


def release(case, gate_field=0):
    a, h, b = case["owners"]
    edges = [(a, h), (a, b)]
    first = case["priority"][0] < case["priority"][1]
    step = 1 if first else -1
    labels = {a: 5 if case["charge"][0] == -3 else 4, b: 0}
    labels[h] = 9 - labels[a]
    sector = Sector(
        edges[::step], labels, (case["strict_write"][0], gate_field)[::step]
    )
    slot = sector.owners.index(b)
    gate = sector.swaps[edges[::step].index((a, b))]
    occupied = np.array([w[slot] != 0 for w in sector.words])
    lower = np.array([w[slot] == 5 for w in sector.words])
    v = sector.launch()
    copied = abs(v) ** 2
    # Forget the entire word after each visit on a separate control.
    from scipy.linalg import expm

    visits = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    results = []
    for n in range(1, 5):
        copied = abs(visits[(n - 1) % 2]) ** 2 @ copied
        z = sector.evolve(n)
        if n in (2, 4):
            results.append(
                dict(
                    count=n,
                    occupied=float(abs(z) ** 2 @ occupied),
                    lower=float(abs(z) ** 2 @ lower),
                    odd=float(sum(abs(z - z[gate]) ** 2) / 4),
                    copied_occupied=float(copied @ occupied),
                    copied_lower=float(copied @ lower),
                )
            )
    return results


def extract(arrays, i):
    keys, r, e, n, p, back, core = arrays
    x, v = int(r[i, 3]), int(e[i, 7])
    if not (0 <= v < 3 and x < 3 and x != v):
        return None
    h, j = int(n[i, x]), int(n[i, v])
    if max(h, j) >= len(r) or not all(
        core[k, 0] == 1 and r[k, 47] == 1 for k in (i, h, j)
    ):
        return None
    if r[j, 1] != 0:
        return None
    assert len({i, h, j}) == 3
    indices = [i, h, j]
    owners = [int(keys[k, 0]) for k in indices]
    assert len(set(owners)) == 3
    assert sorted([int(r[i, 0]), int(r[h, 0])]) == [0, 2]
    assert r[i, 1] == r[h, 1] == 1 and r[j, 0] == 0
    assert e[j, 5] == e[j, 6] == 0
    assert sorted([int(e[i, 6]), int(e[h, 6])]) == [-3, 0]
    for k in (i, h):
        assert e[k, 5] == (-3 if r[k, 0] == 2 else 0)

    def contact(k, slot, strict):
        other = int(back[i, slot])
        assert 0 <= other < 3 and n[k, other] == i and back[k, other] == slot
        assert r[i, 7] >> slot & 1 and r[k, 7] >> other & 1
        assert r[i, 4 + slot] >> 4 == r[k, 4 + other] >> 4 == strict
        assert r[i, 4 + slot] & 3 == (r[k, 4 + other] >> 2) & 3
        assert r[k, 4 + other] & 3 == (r[i, 4 + slot] >> 2) & 3

        def rank(t, z):
            return int(r[t, 8 + 2 * z]) + 256 * int(r[t, 9 + 2 * z])

        assert rank(i, slot) == rank(k, other) > 0
        assert p[i, slot] < 12 and p[k, other] < 12
        return [
            int(keys[i, 0]),
            slot,
            int(p[i, slot]),
            int(keys[k, 0]),
            other,
            int(p[k, other]),
        ], rank(i, slot)

    birth, d = contact(h, x, 1)
    gate, g = contact(j, v, 0)
    y, w = birth[4], gate[4]
    assert r[h, 3] == y and e[j, 7] == w and d != g
    assert e[i, x] == -int(e[h, y]) == int(e[i, 6]) - int(e[i, 5])
    assert e[i, v] == e[j, w] == 0
    assert e[i, 3] == -int(e[j, 3]) == -int(e[i, 6]) and e[i, 4] == e[j, 4] == 0
    digest = sha256(b"".join(a[indices].tobytes() for a in arrays)).hexdigest()
    return dict(
        rows=indices,
        owners=owners,
        source_sha256=digest,
        birth=birth,
        gate=gate,
        loads=r[indices, 0].tolist(),
        settled=r[indices, 1].tolist(),
        charge=e[indices, 6].tolist(),
        priority=[d, g],
        strict_write=[int(e[i, x]), int(e[h, y])],
        booked=e[[i, j], 3].tolist(),
        reset=e[[i, j], 4].tolist(),
    )


def read(run, limit=12, window=65536, catalogue=False):
    raw = (run / "manifest.json").read_bytes()
    meta = json.loads(raw)
    arrays = read_rows(run, meta["owners"])
    _, r, e, _, _, _, core = arrays
    ref = {}
    if catalogue:
        from ....reciprocal_seam.openwave.row_02.catalogue_balance import crosscheck

        assert sha256(raw).hexdigest() == crosscheck.PIN
        saved = json.loads((crosscheck.HERE / "crosscheck.json").read_bytes())
        ref = {v["rows"][0]: v for v in saved["cases"]}
        starts = list(ref)
        index = json.loads(
            crosscheck.checked(
                (crosscheck.LSS / "data/observer-directory/index.json").read_bytes(),
                crosscheck.INDEX,
            )
        )
        rows = [k for v in ref.values() for k in v["rows"]]
        for name, _, _ in FILES:
            for _ in crosscheck.read(
                run.parent,
                index,
                name,
                f"{index['widths'][name]}s",
                {k // index["block"] for k in rows},
            ):
                pass
    else:
        window = min(window, len(r))
        starts = np.flatnonzero(
            (core[:window, 0] == 1)
            & (r[:window, 3] < 3)
            & (e[:window, 7] >= 0)
            & (e[:window, 7] != r[:window, 3])
        ).tolist()
    cases = []
    for i in starts:
        a = extract(arrays, i)
        if a is None:
            continue
        if catalogue:
            v = ref[i]
            assert all(a[k] == v[k] for k in ("birth", "gate", "rows", "reset"))
            assert (
                a["booked"] == v["read"]
                and a["owners"][a["charge"][:2].index(0)] == v["neutral"]
            )
            a.update(footprint=v["id"], witness=v["key"])
        cases.append(dict(archived=a, v4=release(a), shifted_gate=release(a, -1)))
        if len(cases) == limit:
            break
    if catalogue:
        assert len(cases) == min(limit, len(ref))
    return dict(
        schema="reciprocal-seam-v4-follow-1",
        run=meta["run"],
        release=meta["release"],
        seed=meta["seed"],
        manifest_sha256=sha256(raw).hexdigest(),
        shot=0,
        origin_prefix=None if catalogue else window,
        limit=limit,
        selected="quiet-witness" if catalogue else "first eligible native rows",
        reference="zero pre-repair internal links, fixed exterior. shifted_gate starts gate at -1",
        cases=cases,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--limit", type=int, default=12)
    parser.add_argument("--window", type=int, default=65536)
    parser.add_argument("--catalogue", action="store_true")
    args = parser.parse_args()
    if not __debug__ or min(args.window, args.limit) <= 0:
        parser.error("Enable assertions and give positive bounds")
    result = read(args.run, args.limit, args.window, args.catalogue)
    raw = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(raw + "\n")
        print(args.output, len(result["cases"]), "matched preparations")
    else:
        print(raw)


if __name__ == "__main__":
    main()
