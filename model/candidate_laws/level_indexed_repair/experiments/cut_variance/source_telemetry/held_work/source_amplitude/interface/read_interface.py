"""Compare dated tickets at the internal door and replay the marked control."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT, book, incidence, load


def interface(rows, sent, received):
    return tuple(
        (
            ticket,
            *rows[sent[ticket]][1:3],
            *rows[received[ticket]][1:3],
            rows[sent[ticket]][5],
        )
        for ticket in sorted(received)
        if {ticket[0], rows[received[ticket]][0]} == {15, 30}
    )


def classes(by_mask):
    groups = defaultdict(list)
    for mask, key in enumerate(by_mask):
        groups[key].append(mask)
    parts = sorted(groups.values())
    numerators = [sum((-1) ** m.bit_count() for m in part) for part in parts]
    assert sum(numerators) == 0
    return dict(
        classes=parts,
        slopes=[str(Fraction(n, 16)) for n in numerators],
        maxSlopePerUnitRange=str(Fraction(sum(max(n, 0) for n in numerators), 16)),
    )


def analyze():
    results = {}
    reruns = load(HERE / "report-books.json.gz")
    for seed in (1499, 1500, 1501):
        directory = CUT / "nested_sources" if seed == 1501 else CUT
        original = load(directory / f"books-202-{seed}.json.gz")
        state = {int(n): site for n, site in original["sites"].items()}
        assert [(u, v) for u in A for v in state[u]["near"] if v in B] == [(15, 30)]
        bare, pooled = [], []
        enabled, inverted, disabled = [], [], []
        for m in range(16):
            raw = original["modes"]["location"]["runs"][str(m)]["words"]
            w = book(raw)
            r, _, _, sent, received, _, _ = incidence(state, w)
            bare.append(interface(r, sent, received))
            pooled.append((w.get(15, b""), w.get(30, b"")))
            if seed != 1500:
                continue
            for mode, values in (
                ("enabled", enabled),
                ("inverted", inverted),
                ("disabled", disabled),
            ):
                tagged = book(reruns[str(m)][mode])
                assert tagged.keys() == w.keys()
                assert all(
                    bytes(x & 63 for x in tagged[h]) == bytes(x & 63 for x in w[h])
                    for h in w
                )
                rr, _, _, issued, arrived, _, _ = incidence(state, tagged)
                fid = (15, 2, 618)
                payer, recipient = rr[issued[fid]], rr[arrived[fid]]
                assert payer[:3] == (15, 3705, 1851) and recipient[:3] == (
                    30,
                    3610,
                    1804,
                )
                local = [v for v in rr if v[0] == 15]
                two_receipts = all(v[3] >= 3 for v in local[:2])
                assert two_receipts == (m == 12) and local[1][1] < payer[1]
                flag = recipient[5] & 24
                assert flag == (
                    0
                    if mode == "disabled"
                    else 8
                    if two_receipts != (mode == "inverted")
                    else 16
                )
                values.append(int(flag == 8))
        result = dict(
            bridge=classes(bare),
            endpointBooks=classes(pooled),
            ticketsOnZero=bare[0],
            ticketsOnSix=bare[6],
        )
        assert result["bridge"]["maxSlopePerUnitRange"] == "0"
        assert result["endpointBooks"]["maxSlopePerUnitRange"] == (
            "1/16" if seed == 1500 else "0"
        )
        if seed == 1499:
            assert (len(bare[0]), len(bare[6])) == (6, 2)
        if seed == 1500:
            assert all(len(v) == 3 for v in bare)
            result["markedYesMasks"] = {
                name: [m for m, yes in enumerate(v) if yes]
                for name, v in (
                    ("enabled", enabled),
                    ("inverted", inverted),
                    ("disabled", disabled),
                )
            }
            result["markedYesSlopes"] = {
                name: str(Fraction(sum((-1) ** m.bit_count() for m in masks), 16))
                for name, masks in result["markedYesMasks"].items()
            }
            assert result["markedYesSlopes"] == dict(
                enabled="1/16", inverted="-1/16", disabled="0"
            )
        if seed == 1501:
            assert not any(bare)
        results[str(seed)] = result
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    results = json.dumps(analyze(), indent=2) + "\n"
    path = HERE / "records.json"
    if args.write:
        path.write_text(results)
    assert path.read_text() == results
    print("48 original clearings and 48 native report controls verified.")
