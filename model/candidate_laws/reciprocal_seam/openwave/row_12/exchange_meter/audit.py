"""Independent two-pass Level 202 audit of the SWAP contrast.

Read only the material windows and keys before forming predictions. Never import
the meter, the prior gate banks, the archive helpers or the sharp-basis reader.
"""

import argparse
import functools
import json
import operator
from collections import Counter
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
from struct import unpack

HERE = Path(__file__).resolve().parent
RUN = "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
SHOT = 0


def verify(ok):
    if not ok:
        raise ValueError("Independent exchange audit failed")


def contrast(positive, negative):
    # Relative occupancy of the two normalized reference preparations.
    raw = [
        Fraction(positive.count(i), len(positive))
        - Fraction(negative.count(i), len(negative))
        for i in range(7)
    ]
    e = -raw[5]
    verify(e > 0 and raw[0] == raw[4] == 0 and raw[1] == raw[2] == raw[3])
    return e, tuple(q / e for q in raw)


def label(key, seed):
    counter = 0
    while True:
        h = sha256(b"reciprocal-seam-electric-stock\0")
        for k in (seed, SHOT, key, counter):
            h.update(k.to_bytes(8, "little"))
        value = h.digest()[0]
        if value < 255:
            return 1 + value % 5
        counter += 1


def select(read, n, seed, charges):
    calibration = []
    chosen = {"vacant_receiver": [], "held_singles": []}

    def contact(i, s):
        j = unpack("<3I", read("neighbors.u32", i))[s]
        if j >= n or not read("core-mask.u8", j)[0]:
            return None
        t = read("reverse.u8", i)[s]
        verify(
            t < 3
            and unpack("<3I", read("neighbors.u32", j))[t] == i
            and read("reverse.u8", j)[t] == s
        )
        a, b = read("rows.u8", i), read("rows.u8", j)
        verify((a[7] >> s) & 1 and (b[7] >> t) & 1)
        verify(
            int.from_bytes(a[8 + 2 * s : 10 + 2 * s], "little")
            == int.from_bytes(b[8 + 2 * t : 10 + 2 * t], "little")
            > 0
        )
        return j, t, b

    def tag(i):
        if not read("rows.u8", i)[0]:
            return 0
        return label(int.from_bytes(read("keys.u64", i), "little"), seed)

    for block, name in enumerate(chosen, 1):
        for i in range(block * n // 3, block * n // 3 + 4096):
            if not read("core-mask.u8", i)[0]:
                continue
            a = read("rows.u8", i)
            if block == 1 and a[0] == 0:
                for s in range(3):
                    if a[4 + s] // 16 != 1:
                        continue
                    peer = contact(i, s)
                    if peer:
                        j, t, b = peer
                        verify(b[0] == 2 and b[4 + t] // 16 == 1)
                        calibration.append((i, s, j, t))
            if a[22] != 1:
                continue
            s = a[23]
            peer = contact(i, s)
            if not peer:
                continue
            j, t, b = peer
            if a[0] != a[1] or b[0] != b[1] or sorted((a[0], b[0])) != [block - 1, 1]:
                continue
            near, u, far, v = (i, s, j, t) if a[0] <= b[0] else (j, t, i, s)
            x, y = tag(near), tag(far)
            chosen[name].append((near, u, far, v, x, y, charges[y] - charges[x]))
    return calibration, chosen


def sign(x):
    return (x > 0) - (x < 0)


def compare(read, calibration, chosen, alt):
    def electrode(i):
        return unpack("8b", read("electric.i8", i))

    def primary(i, s, j, t):
        a, b = electrode(i), electrode(j)
        verify(a[s] == -b[t] and a[s] != -128)
        return a[s]

    weak = Counter(primary(*entry) for entry in calibration)
    verify(set(weak) == {0, -3})
    e = -min(weak)
    results = {}
    differences = {}
    all_owners = []
    for name, samples in chosen.items():
        seen = Counter()
        data = []
        alt_errors = alt_wrong_sign = 0
        arms = []
        for i, s, j, t, x, y, q in samples:
            a, b = electrode(i), electrode(j)
            verify((a[7], b[7]) == (s, t))
            verify((a[s], a[3], a[4]) == (-b[t], -b[3], -b[4]))
            verify(a[s] == a[4] and a[3] != -128 and a[4] != -128)
            observed = Fraction(a[3] - a[s], e)
            verify(q == observed == Fraction(b[t] - b[3], e))
            seen[x, y] += 1
            data.append([i, j, x, y, str(q)])
            arms.append(str(q))
            all_owners.extend((i, j))
            for pair, pulse in [((x, y), observed), ((y, x), -observed)]:
                verify(differences.setdefault(pair, pulse) == pulse)
            trial = alt[y] - alt[x]
            alt_errors += int(trial != q)
            alt_wrong_sign += int(sign(trial) != sign(q))
        verify(len(arms) == len({(r[0], r[1]) for r in data}))
        verify(len(seen) == (5 if name == "vacant_receiver" else 25))
        digest = sha256(json.dumps(data, separators=(",", ":")).encode()).hexdigest()
        results[name] = {
            "trials": len(data),
            "ordered_assignment_predictions_sha256": digest,
            "source_destination_counts": [
                [seen[x, y] for y in range(1, 6)]
                for x in ([0] if name == "vacant_receiver" else range(1, 6))
            ],
            "predicted_in_weak_units": dict(sorted(Counter(arms).items())),
            "alternative_errors": alt_errors,
            "alternative_sign_errors": alt_wrong_sign,
        }
    verify(len(all_owners) == len(set(all_owners)))
    # Reconstruct all differences independently from the five occupied-to-vacuum edges.
    differences[0, 0] = Fraction(0)
    verify(len(differences) == 36)
    potential = [differences[0, i] for i in range(6)]
    verify(all(q == potential[y] - potential[x] for (x, y), q in differences.items()))
    return {
        "strict": dict(sorted((str(k), v) for k, v in weak.items())),
        "inferred_primitive_values": [str(v) for v in potential],
        "banks": results,
    }


def operator_audit(values):
    from ....electric import repair_terms, swap_term

    count = 0
    for a, b in product(range(7), repeat=2):
        terms = repair_terms(a, b) + (swap_term(a, b),)
        for t in terms:
            verify(t.amplitude != 0)
            for f in values:
                verify(f[a] + f[b] == f[t.left] + f[t.right])
            count += 1
    return count + 49  # Identity arms of withhold.


def regions(archive, meter, other):
    # Decode the Level 1 graph afresh. Use conditionally odd pairs as the only grouping.
    d = archive / "level1"
    raw = (d / "manifest.json").read_bytes()
    pin = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    verify(sha256(raw).hexdigest() == pin)
    files = json.loads(raw)["files"]

    def load(name):
        data = (d / "material" / name).read_bytes()
        verify(sha256(data).hexdigest() == files["level1/material/" + name]["sha256"])
        return data

    adjacent = unpack("<240I", load("neighbors.u32"))
    reverse = load("reverse.u8")
    rows = load("rows.u8")
    graph = [set() for _ in range(80)]
    for k, y in enumerate(adjacent):
        x, s = divmod(k, 3)
        t = reverse[k]
        verify(adjacent[3 * y + t] == x and reverse[3 * y + t] == s)
        if rows[48 * x + 7] >> s & 1 and rows[48 * y + 7] >> t & 1:
            graph[x].add(y)
    directory = HERE.parents[1] / "row_13/recovered_constituents"
    native = json.loads((directory / "native-detector.json").read_bytes())
    readings = json.loads((directory / "readings.json").read_bytes())
    verify(
        native["level1_manifest_sha256"] == readings["level1_manifest_sha256"] == pin
    )
    cases = {}
    for order, panels in native["sources"].items():
        pack = readings["packings"][order]
        for kind, trial in panels.items():
            contacts = trial["odd_port_comparisons"]
            pairs = [
                o["owners"] for o in contacts if Fraction(o["odd_probability"]) == 1
            ]
            verify(
                len(contacts) == 15
                and len(pairs) == 3
                and len(set(functools.reduce(operator.iadd, pairs, []))) == 6
            )
            key = (
                "neutral" if kind == "neutral" else str(min(pack["vacant_spectators"]))
            )
            vacancies = pack["comparisons"][kind][key]["star_envelopes"]["joined"][
                "missing_weaks"
            ]
            sites = {}
            for u, v in pairs:
                (common,) = graph[u] & graph[v]
                centre = 0 if common in vacancies else 5
                sites[common] = tuple(
                    2 * score[1] + score[centre] for score in (meter, other)
                )
            verify(len(sites) == 3)
            values, tests = zip(*(sites[i] for i in trial["mother_observers"]))
            verify([3 * x for x in values] == trial["raw_facing_cut_sums"])
            verify(all(a != b for a, b in zip(values, tests)))
            cases[order + "_" + kind] = {
                "total": str(sum(values)),
                "sum_of_squares": str(sum(a * a for a in values)),
                "alternative_total": str(sum(tests)),
            }
    return {"manifest_sha256": pin, "sets": cases}


def audit(archive):
    directory = archive / RUN
    raw = (directory / "manifest.json").read_bytes()
    verify(sha256(raw).hexdigest() == MANIFEST)
    m = json.loads(raw)
    verify(m["run"] == RUN and m["release"] == "20261203-electric-seams-v1")
    verify(
        m["electric_kernel_sha256"]
        == sha256(
            (HERE.parents[2] / "coupled/electric_run.cpp").read_bytes()
        ).hexdigest()
    )
    first, meter = contrast([1, 2, 3], [5])
    meter = (*meter[:6], meter[4] + meter[5])
    second, other = contrast([1, 2, 3], [5, 6])
    verify(other[6] == other[4] + other[5])
    sizes = {
        "core-mask.u8": 1,
        "keys.u64": 8,
        "neighbors.u32": 12,
        "reverse.u8": 3,
        "rows.u8": 48,
        "electric.i8": 8,
    }
    with ExitStack() as files:
        opened = {}

        def read(name, index):
            size = sizes[name]
            if name not in opened:
                f = directory / "material" / name
                verify(
                    f.stat().st_size
                    == size * m["owners"]
                    == m["files"][RUN + "/material/" + name]["bytes"]
                )
                opened[name] = files.enter_context(f.open("rb"))
            handle = opened[name]
            handle.seek(size * index)
            return handle.read(size)

        calibration, chosen = select(read, m["owners"], m["seed"], meter)
        verify("electric.i8" not in opened)
        predictions = compare(read, calibration, chosen, other)
    summary = (directory / "material/electric-summary.json").read_bytes()
    verify(
        sha256(summary).hexdigest()
        == m["files"][RUN + "/material/electric-summary.json"]["sha256"]
    )
    verify(json.loads(summary)["shot"] == SHOT)
    primary = json.loads((HERE / "comparison.json").read_bytes())
    require_main = primary["level202"]
    verify(
        require_main["manifest_sha256"] == MANIFEST
        and require_main["strict_calibration"] == predictions["strict"]
    )
    for name, bank in predictions["banks"].items():
        for k in (
            "trials",
            "predicted_in_weak_units",
            "ordered_assignment_predictions_sha256",
        ):
            verify(require_main["results"][name][k] == bank[k])
    return {
        "manifest_sha256": MANIFEST,
        "release": m["release"],
        "sharp_shot": SHOT,
        "single_raw_unit": str(first),
        "single_with_additive_double": [str(x) for x in meter],
        "all_occupied_raw_unit": str(second),
        "all_occupied_alternative": [str(x) for x in other],
        "conserved_material_terms": operator_audit([meter, other]),
        "independent_reread": predictions,
        "level1": regions(archive, meter, other),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    record = audit(args.archive)
    path = HERE / "audit.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2) + "\n")
    else:
        verify(record == json.loads(path.read_bytes()))
    print(record["independent_reread"])
