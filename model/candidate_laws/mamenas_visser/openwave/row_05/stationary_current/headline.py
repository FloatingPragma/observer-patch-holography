"""Reconstruct the two laboratories' polarimetry, conditioning and purity from their compressed banks."""

import gzip
from hashlib import sha256
import json
import math
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
HANDS = (0, 1, -1)
SPIN = (-1, 0, 1)


def banks(name, expected_hash):
    data = gzip.decompress((HERE / name).read_bytes())
    assert sha256(data).hexdigest() == expected_hash, name
    return json.loads(data)


def check(a, b, tol=2e-9):
    if a is None or b is None:
        assert a is b, (a, b)
    else:
        assert abs(a - b) <= tol, (a, b, tol)


def radius(n):
    return math.sqrt(2 * math.log(2 * 4096 / 0.01) / n)


def strip(record, shots, size):
    assert len(record) == 1 + size and sum(record) == shots
    assert all(isinstance(n, int) and n >= 0 for n in record)
    return record[1:]


def signed(counts, signs):
    return sum(n * s for n, s in zip(counts, signs, strict=True))


def read_joint(record, shots, words, decoder):
    items = strip(record, shots, 3 * words * 6)
    by_hand = []
    for hand in (1, 2):
        partial = items[hand * words * 6 : (hand + 1) * words * 6]
        hits = joint = remote = decoded = 0
        for w in range(words):
            a, b, c, d, e, f = partial[6 * w : 6 * w + 6]
            hit_spin = c - a
            both = hit_spin + f - d
            hits += a + b + c
            joint += hit_spin
            remote += both
            decoded += (1 if decoder[w] == "+" else -1) * both
        n = sum(partial)
        by_hand.append(
            {
                "n": n,
                "hits": hits,
                "selected": hits / n,
                "joint": joint / n,
                "selected_spin": joint / hits if hits else None,
                "remote": remote / n,
                "decoded": decoded / n,
            }
        )
    return by_hand


def delta(pair, key):
    x, y = (row[key] for row in pair)
    return x - y if x is not None and y is not None else None


def width(pair, key="n"):
    return sum(radius(row[key]) for row in pair)


def read_face(record, shots, words):
    items = strip(record, shots, 3 * words * 3)
    out = []
    for h in (1, 2):
        part = items[h * words * 3 : (h + 1) * words * 3]
        out.append(sum(part[1::3]) - sum(part[2::3]))
        out[-1] /= sum(part)
    return out[0] - out[1]


def main():
    verify = runpy.run_path(str(HERE / "orbital.py"))["verify"]
    distances = verify()
    r = json.loads((HERE / "results.json").read_bytes())
    raw = banks("counts.json.gz", r["counts_sha256"])
    q = r["shots"]
    observed = []
    for arm, stops in r["word_stops"].items():
        for t in stops:
            name = f"{arm}/{t}"
            table = r["runs"][name]
            code = r["word_decoder"][name]
            assert len(code) == 2**t and set(code) <= {"+", "-"}
            check(table["max_word_probability_difference"], 0)
            for lab in range(2):
                pair = read_joint(raw.pop(f"{name}/{lab}/joint"), q, 2**t, code)
                face = read_face(raw.pop(f"{name}/{lab}/face"), q, 2**t)
                fit = table["stations"][lab]
                theory = table["terminal"]
                check(face, fit["source"])
                # Face banks are independent of the joint banks. Use their original
                # per-hand eligible counts in simulation intervals for the other channel.
                for k, key in (
                    ("remote", "remote"),
                    ("remote_reading_word", "decoded"),
                    ("remote_on_return", "selected_spin"),
                ):
                    value = delta(pair, key)
                    check(value, fit[k])
                    if value is not None:
                        check(
                            value,
                            theory[k],
                            width(pair, "hits" if key == "selected_spin" else "n"),
                        )
                check(theory["remote"], 0)
                check(theory["remote_reading_word"], 0)
                if t >= 3 and arm == "boundary":
                    check(theory["source"], 0)
                if name == "boundary/12":
                    observed.append((delta(pair, "selected_spin"), width(pair, "hits")))
    for name, stats in r["repeated_calendar"].items():
        hand, t = map(int, name.split("/"))
        assert 0 < stats["pre_purity"] <= 0.5
        assert stats["post_purity"] <= stats["pre_purity"] + 1e-9
        assert (
            stats["sum_current_squared"]
            <= 48 * stats["sum_internal_purity_loss"] + 1e-9
        )
        assert stats["sum_internal_purity_loss"] <= stats["total_loss"] + 1e-9
        for lab in range(2):
            for moment in ("pre", "post"):
                b = raw.pop(f"long/{name}/{lab}/{moment}")
                assert len(b) == 5 and sum(b) == q and min(b) >= 0
                n = sum(b[-2:])
                check((b[-1] - b[-2]) / n, stats[moment + "_purity"], radius(n))
            for field, signs in (("source", HANDS), ("remote", SPIN)):
                b = strip(raw.pop(f"long/{name}/{lab}/{field}"), q, 3)
                check(signed(b, signs) / sum(b), stats[field], radius(sum(b)))
    for t in (2, 12):
        for lab in range(2):
            p = strip(raw.pop(f"pilot/{t}/{lab}"), q, 9)
            assert p[1] > 0 and p[5] > 0 and p[6] > 0 and p[1] + p[5] + p[6] == sum(p)
    assert not raw
    crossed = json.loads((HERE / "crossed.json").read_bytes())
    raw = banks("crossed-counts.json.gz", crossed["count_sha256"])
    high = crossed["precision_shots"]
    references = []
    for name, item in crossed["entries"].items():
        arm, step = name.split("/")
        words = 2 ** int(step)
        assert max(map(abs, item["cartesian_optimal_posted_word"])) < 2e-9
        assert max(map(abs, item["cartesian_signed"])) < 2e-9
        for verifier, v in item["verifiers"].items():
            key = f"{name}/verifier{verifier}"
            model = v["law"]["positive_minus_negative"]
            for batch, shots, targets in (
                ("", q, v["stations"]),
                ("precision/", high, crossed["precision"].get(key, [])),
            ):
                for lab, target in enumerate(targets):
                    pair = read_joint(
                        raw.pop(f"{batch}{key}/{lab}"), shots, words, "+" * words
                    )
                    for k in ("selected", "joint", "selected_spin"):
                        measured = delta(pair, k)
                        check(measured, target["positive_minus_negative"][k])
                        if measured is not None:
                            check(
                                measured,
                                model[k],
                                width(pair, "hits" if k == "selected_spin" else "n"),
                            )
                    if step == "12" or arm in ("erased", "internal"):
                        check(model["joint"], 0)
                        if model["selected_spin"] is not None:
                            check(model["selected_spin"], 0)
                    if batch and arm == "boundary":
                        check(model["joint"], 0)
                        check(abs(model["selected"]), 1 / 3)
                        check(model["selected_spin"], 0.0047603136)
                        assert delta(pair, "selected_spin") > width(pair, "hits")
                        if verifier == "1":
                            references.append(
                                (
                                    delta(pair, "selected_spin"),
                                    width(pair, "hits"),
                                    delta(pair, "joint"),
                                    width(pair),
                                )
                            )
                    if batch and arm in ("parked", "erased"):
                        check(model["selected_spin"], 0)
    assert not raw and len(references) == len(observed) == 2
    print(
        "Squared global distinguishability at offers 0, 1, 2, 3:",
        [str(x[1]) for x in distances[:4]],
    )
    for lab, (conditional, bound, numerator, num_bound) in enumerate(references):
        m, mb = observed[lab]
        print(
            f"Station {lab + 1}: fixed return at two offers {conditional:+.7f} ±{bound:.7f}; "
            f"signed joint difference {numerator:+.7f} ±{num_bound:.7f}; "
            f"launch-matched return at twelve {m:+.7f} ±{mb:.7f}."
        )
    print(
        "Every counted bank balances. The orbit-only stationary magnetic dipole criterion is open."
    )


if __name__ == "__main__":
    main()
