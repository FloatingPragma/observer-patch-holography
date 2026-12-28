"""Read primary and held collector debits, whole serial trails and independent presets."""

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import decode

OPENINGS = (42, 2, 15, 0)
OUTPUTS = (1301, 1311)
SOURCES = {"A": 1679, "B": 1689}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def ports(books, doors):
    _, end, _ = decode(books, doors, 653)
    assert all(e["gate"] in OUTPUTS for e in end)
    return tuple(sum(e["gate"] == u for e in end) for u in OUTPUTS)


def means(raw):
    doors = {int(k): v for k, v in raw["doors"].items()}
    counts = defaultdict(set)
    for key, shot in raw["shots"].items():
        opening, mode, *_label = key.split("/")
        counts[int(opening), mode].add(ports(shot["books"], doors))
    assert all(len(out) == 1 for out in counts.values())
    wrong = []
    pairs = []
    single = []
    for i in OPENINGS:
        (a,), (b,) = counts[i, "A"], counts[i, "B"]
        assert a == b and sum(a) == 1
        single.append(tuple(x + y for x, y in zip(a, b)))
        (pair,) = counts[i, "same"]
        assert counts[i, "same"] == counts[i, "clear"] == counts[i, "apart"]
        wrong.append(pair[a.index(0)])
        pairs.append(pair)

    def average(values):
        return [str(Fraction(sum(col), len(values))) for col in zip(*values)]

    return dict(
        exposures=len(raw["shots"]),
        wrong_port_pair_counts=wrong,
        mean_wrong_count=str(Fraction(sum(wrong), len(wrong))),
        sum_of_single_means=average(single),
        pair_means=average(pairs),
    )


def suffix(prefix, whole):
    assert all(whole[u].startswith(old) for u, old in prefix.items())
    return {
        u: data[len(prefix.get(u, "")) :]
        for u, data in whole.items()
        if len(data) > len(prefix.get(u, ""))
    }


def mechanical(books):
    return {u: bytes(w & 7 for w in bytes.fromhex(t)).hex() for u, t in books.items()}


def score():
    data = load(HERE / "books.json.gz")
    new = data["cases"]
    doors = {int(k): v for k, v in data["doors"].items()}
    results = {}
    for device in ("primary", "held"):
        raw = load(
            HERE.parent
            / ("books.json.gz" if device == "primary" else "held-books.json.gz")
        )
        flux = means(raw)
        expected_wrong = [0, 0, 1, 1] if device == "primary" else [0, 1, 1, 1]
        expected_mean = ["1", "1"] if device == "primary" else ["5/4", "3/4"]
        assert (
            flux["wrong_port_pair_counts"] == expected_wrong
            and flux["pair_means"] == expected_mean
        )
        assert flux["sum_of_single_means"] == ["1", "1"]
        table = {}
        source_changes = []
        equal_serial = 0

        def old(i, k):
            key = f"{i}/{k}" + ("/blank" if device == "primary" else "")
            return raw["shots"][key]["books"]

        for i in OPENINGS:
            out = {}
            for order in ("BA", "AB"):
                first, second = order
                head = old(i, first)
                stem = f"{device}/{i}/{order}"
                serial = new[stem + "/serial"]
                assert sum(ports(serial, doors)) == 2
                leg = suffix(head, serial)
                if order == "BA":
                    assert serial == old(i, "clear")
                if str(SOURCES[second]) in head:
                    prior = head[str(SOURCES[second])]
                    advance = sum((w & 7) < 3 for w in bytes.fromhex(prior)) % 3
                    source_changes.append(
                        dict(
                            opening=i,
                            order=order,
                            second_source=SOURCES[second],
                            prior_hex=prior,
                            advance=advance,
                        )
                    )
                outputs = ""
                for mode in ("00", "10", "01", "11"):
                    trial = new[stem + "/" + mode]
                    n = ports(trial, doors)
                    assert sum(n) == 1
                    outputs += "LR"[n.index(1)]
                    if mode == "00":
                        assert trial == old(i, second)
                    if mode == "11":
                        assert mechanical(trial) == mechanical(leg)
                        if trial == leg:
                            equal_serial += 1
                out[order] = outputs
            assert out["AB"] == out["BA"]
            table[str(i)] = out["BA"]
            assert not new[f"{device}/{i}/AB/dark"]
        assert [(x["opening"], x["order"], x["advance"]) for x in source_changes] == [
            (2, "AB", 1)
        ]
        if device == "primary":
            assert table == {"42": "LLLL", "2": "RRRR", "15": "LRLR", "0": "RRRL"}
        else:
            assert table == {"42": "LLLL", "2": "RRRL", "15": "LRLR", "0": "RRLL"}
        results[device] = dict(
            archived_flux=flux,
            same_four_outputs_in_both_orders=table,
            previously_visited_second_sources=source_changes,
            mechanically_matching_second_legs=8,
            matching_including_marks=equal_serial,
        )
    assert len(new) == 88
    return dict(
        exposures=len(new),
        preset_order=["00", "10", "01", "11"],
        openings=OPENINGS,
        results=results,
    )


if __name__ == "__main__":
    result = score()
    path = HERE / "readings.json"
    if "--record" in sys.argv:
        path.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(json.dumps(result)) == json.loads(path.read_text())
    print(
        "Verified all 88 new and 84 archived exposures, including the 16 complete mechanical second legs."
    )
