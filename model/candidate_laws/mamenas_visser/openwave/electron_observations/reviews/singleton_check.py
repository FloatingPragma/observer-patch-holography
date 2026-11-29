"""Independent charge, parked-reference overlap and address census on sphere singletons."""

import argparse
import gzip
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path


FORM = "417096da06d82981ba0088e27aa6ad47a8eddbd3fb2ce178bcd9ae26d21053aa"
OLD = "a121e0d544cedd507b30e3342c65ce885b6afcdc0a0b54b093f32f25b7118a5b"
ROOT = Path(__file__).resolve().parents[2]
STOPS = (0, 1, 64, 256, 1024)


def archived(path, expected):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == expected, path
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def source_words(formation):
    selected = {}
    n = 0
    for level, region in formation["levels"].items():
        words = region["initial_words"]
        assert len(words) == 4096
        for address, word in enumerate(words):
            if word.bit_count() == 1:
                port = word.bit_length() - 1
                selected[f"{level}/{address}/{port}"] = word
                n += 1
    assert n == 18
    template = formation["levels"]["13"]["initial_words"][0]
    assert template.bit_count() == 6
    for port in (1, 2, 4, 10):
        assert template & (1 << port)
        selected[f"13/0/{port}"] = template
    return selected


def parked_archive(old, key, age, lab):
    # A single independent laboratory measured the full sign on the original
    # return before the new mixed contact. Optical deadlines happen afterwards.
    h = old["panels"][key][f"native/{age}"][lab]
    assert len(h) == 27 and sum(h) == old["shots"] and sum(h[18:]) == 0
    return 1 - 2 * sum(h[9:18]) / sum(h)


def finite_history(start, edges, reverse_last):
    live = [Fraction(i == start) for i in range(12)]
    pure = live.copy()
    census = {"marked": [], "clear": []}
    snapshots = {}
    for step in range(1, 391):
        ix = (step - 1) % 30
        a, b = edges[29 - ix if reverse_last and step > 360 else ix]
        marks = (live[a] + live[b]) / 2
        loss = (pure[a] - pure[b]) ** 2 / 2
        census["marked"].append(marks)
        census["clear"].append(loss)
        live[a] = live[b] = marks / 2
        pure[a] = pure[b] = (pure[a] + pure[b]) / 2
        if step in (30, 120, 360, 390):
            mixed_total = sum(live)
            coherent_total = sum(x * x for x in pure)
            assert mixed_total + sum(census["marked"]) == 1
            assert coherent_total + sum(census["clear"]) == 1
            snapshots[step] = mixed_total, coherent_total, live.copy(), pure.copy()
    for name, total in zip(("marked", "clear"), snapshots[390][:2]):
        census[name].append(total)
    return census, snapshots


def radius(n, extent=1):
    # At most 2^18 selected old/new events or conditional means. Sum their
    # individual conditional risks to control the family at 1% under sampling.
    return extent * math.sqrt(math.log(2 * 2**18 / 0.01) / (2 * n))


def close(actual, expected, tolerance):
    if abs(actual - expected) > tolerance:
        raise ArithmeticError(f"{actual=} {expected=} {tolerance=}")


def delivered(data, formation, old):
    # Compare independently generated, opposite-station pre-delivery SWAP with
    # the same marked material after the actual delivery and both analyzer turns.
    sources = source_words(formation)
    assert data["sources"].keys() == sources.keys()
    n = data["starts"]
    assert n == 2**20 and data["exposures"] == list(STOPS)
    largest = {"overlap_pre_vs_post": 0.0, "polarization": 0.0, "two_readers": 0.0}
    total_launches = comparison_count = closed = 0
    peaks = []
    for key, word in sources.items():
        panel = data["sources"][key]
        port = int(key.split("/")[-1])
        clear_neighbours = [
            b if a == port else a
            for a, b in data["seams"]
            if port in (a, b) and not word & (1 << (b if a == port else a))
        ]
        assert panel["cell_word"] == word and panel["partner"] == min(clear_neighbours)
        assert len(panel["readings"]) == len(STOPS) * 3
        per_lab = [[], []]
        for age in STOPS:
            for arm in ("native", "erased", "idle"):
                for lab, row in enumerate(panel["readings"][f"{arm}/{age}"]):
                    pair, pol = row["pair"], row["spin"]
                    assert (len(pair), len(pol), sum(pair), sum(pol)) == (64, 24, n, n)
                    assert all(type(k) is int and k >= 0 for k in pair + pol)
                    total_launches += 2 * n
                    aligned_total = 0
                    expected = (
                        parked_archive(old, key, age, 1 - lab)
                        if arm == "native"
                        else (1 / 3 if arm == "erased" else 1)
                    )
                    old_error = radius(old["shots"], 2) if arm == "native" else 0
                    for first in range(2):
                        for address in range(4):
                            start = (first * 4 + address) * 8
                            seq = pair[start : start + 8]
                            index = (first * 4 + address) * 3
                            p = pol[index : index + 3]
                            if address in (0, 3):
                                assert not any(seq + p)
                                continue
                            if arm == "native":
                                comparison_count += 1
                            a, spins = sum(seq), sum(p)
                            close(a / n, 1 / 4, radius(n))
                            close(spins / n, 1 / 4, radius(n))
                            # Second sign (+,-), then left/right orbital projection (no, yes).
                            assert seq[0] == seq[4] == seq[7] == 0
                            aligned = seq[3] / a
                            minus = sum(seq[4:]) / a
                            spin = (p[0] - p[2]) / spins
                            if arm == "native":
                                largest["overlap_pre_vs_post"] = max(
                                    largest["overlap_pre_vs_post"],
                                    abs(aligned - expected),
                                )
                            close(aligned, expected, old_error + radius(a))
                            close(p[1] / spins, expected, old_error + radius(spins))
                            close(1 - 2 * minus, expected, old_error + radius(a, 2))
                            close(spin, 0, radius(spins, 2))
                            largest["polarization"] = max(
                                largest["polarization"], abs(spin)
                            )
                            largest["two_readers"] = max(
                                largest["two_readers"], abs(aligned - (1 - 2 * minus))
                            )
                            for outcome in (1, 2, 5, 6):
                                close(
                                    seq[outcome] / a,
                                    (1 - expected) / 4,
                                    radius(a) + old_error / 4,
                                )
                            aligned_total += seq[3]
                            closed += a
                    if arm == "native":
                        per_lab[lab].append(1 - aligned_total / n)
        peaks.append((key, min(max(x) for x in per_lab)))
    assert comparison_count == 22 * 5 * 2 * 4 and closed * 2 == total_launches
    print("opposite-station envelope", largest, "comparisons", comparison_count)
    print("pair plus separate spin-meter launches", total_launches)
    print(
        "18 natural: smallest best simultaneous loss in axial overlap",
        min(v for k, v in peaks if not k.startswith("13/0/")),
    )
    print(
        "four additional templates: range of best losses",
        min(v for k, v in peaks if k.startswith("13/0/")),
        max(v for k, v in peaks if k.startswith("13/0/")),
    )


def check_bin(k, n, p):
    assert type(k) is int and 0 <= k <= n and -1e-14 <= p <= 1 + 1e-14
    p = min(1.0, max(0.0, float(p)))
    if p == 0 or p == 1:
        assert k == n * p
    else:
        log = math.log(2 * 2**18 / 0.01)
        close(k, n * p, math.sqrt(2 * n * p * (1 - p) * log) + 2 * log / 3)


def cmoment(weights, perm):
    phase = list(range(12))
    moments = []
    for _ in range(5):
        moments.append(sum(a * weights[j] for a, j in zip(weights, phase)))
        phase = [perm[i] for i in phase]
    assert phase == list(range(12))
    return [
        sum(float(m) * math.cos(2 * math.pi * q * k / 5) for k, m in enumerate(moments))
        / 5
        for q in range(5)
    ]


def spatial(data):
    seams, perm, n = data["seams"], data["fivefold_permutation"], data["shell_starts"]
    assert n == 2**26 and len(seams) == 30
    assert len(set(perm)) == 12
    fixed = [i for i in range(12) if perm[i] == i]
    assert len(fixed) == 2 and len(data["shell"]) == 48
    accepted_360 = [0, 0]
    angle_launches = ledger_launches = 0
    bright_ages = {30: [], 120: [], 360: []}
    exact_charge, exact_clear = [], []
    for start in range(12):
        for reverse in (0, 1):
            census, snaps = finite_history(start, seams, reverse)
            for marked in (0, 1):
                name = "marked" if marked else "clear"
                panel = data["shell"][f"{marked}/{start}/{reverse}"]
                assert bool("angles" in panel) == (not reverse)
                for counts in panel["failures"]:
                    assert len(counts) == 391 and sum(counts) == n
                    for k, p in zip(counts, census[name]):
                        check_bin(k, n, p)
                    ledger_launches += n
                    accepted_360[marked] += sum(counts[360:])
                if start == 0 and marked:
                    print(
                        "marked p0 sweep 13",
                        "reverse" if reverse else "forward",
                        float(snaps[390][0] / snaps[360][0]),
                    )
                if reverse:
                    continue
                if marked:
                    exact_charge.append(float(snaps[360][0]))
                else:
                    exact_clear.append(float(snaps[360][1]))
                for age, banks in panel["angles"].items():
                    index = int(age)
                    m, h, w, a = snaps[index]
                    f = sum(w[i] for i in fixed)
                    prob = (
                        ([float((m + 4 * f) / 5)] + [float((m - f) / 5)] * 4)
                        if marked
                        else cmoment(a, perm)
                    )
                    ps = [1 - float(m if marked else h), *prob]
                    for counts in banks:
                        assert len(counts) == 6 and sum(counts) == n
                        for k, p in zip(counts, ps):
                            check_bin(k, n, p)
                        if marked:
                            bright_ages[index].append(sum(counts[1:]))
                        angle_launches += n
    print("first-failure launches", ledger_launches, "angular launches", angle_launches)
    print("all census banks surviving 360, clear and charged", accepted_360)
    print(
        "recorded charged angular cohort sizes by age",
        {k: (min(v), max(v)) for k, v in bright_ages.items()},
    )
    print(
        "360 chosen signs, charge min/max",
        min(exact_charge),
        max(exact_charge),
        "clear min/max",
        min(exact_clear),
        max(exact_clear),
    )
    assert accepted_360[1] == 0 and max(bright_ages[360]) == 0


def main(root):
    folder = root / "row_04/sphere_coincidence"
    formation = archived(folder / "formation.json.gz", FORM)
    old = archived(folder / "counts.json.gz", OLD)
    current = archived(
        root / "row_06/charged_singleton/counts.json.gz",
        "e78e1d7ce9a7fb488a1077ced97c41ddf429576b63dcdc50a0f9efbe4693de3b",
    )
    delivered(current, formation, old)
    spatial(current)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("openwave", type=Path, nargs="?", default=ROOT)
    main(parser.parse_args().openwave)
