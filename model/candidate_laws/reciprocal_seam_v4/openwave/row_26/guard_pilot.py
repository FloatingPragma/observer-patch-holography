"""An outside receiver reads the completion contrast with a fresh weak pilot."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ....reciprocal_seam import electric as e

OUT = Path(__file__).with_suffix(".json")
BANK = (
    Path(__file__).resolve().parents[3] / "reciprocal_seam/openwave/row_26/rim_capacity"
)
SLOTS = [(0,), (1, 2, 3, 4, 5), (6,)]
GUARDS = (1597173357, 1597173370)


def pilot(left=6):
    rows = Counter()
    for term in e.repair_terms(left, 6 - left):
        rows[term.left] += Q(term.amplitude**2)
    assert rows == {4: Q(1, 2), 5: Q(1, 2)}
    return rows


def meter(stock, weights):
    """Squared change and detector hit on blank, oriented from receiver to stock."""
    squared, hit = Q(0), Q(0)
    for i, p in weights.items():
        out = e.swap_term(i, stock)
        restore = e.swap_term(out.left, out.right, out.flux)
        assert (restore.left, restore.right, restore.flux) == (i, stock, 0)
        squared += p * out.flux**2
        hit += p * int(abs(out.flux) == 4)
    return squared, hit


def at_load(load, weights):
    bank = SLOTS[load]
    return [
        sum(values, Q(0)) / len(bank)
        for values in zip(*(meter(j, weights) for j in bank), strict=True)
    ]


def read():
    paths = [BANK / "receipt.json", BANK / "full-cut.json", BANK / "crossings.json"]
    source, cut, survey = [json.loads(p.read_text()) for p in paths]
    assert (
        source["owners"] == cut["owners"]
        and source["manifests"] == cut["manifests"] == survey["manifest_sha256"]
    )
    crossings = cut["enrolled_crossings"]
    assert len(crossings) == 7
    counts = Counter(i for i, _ in crossings)
    assert [counts[i] for i in GUARDS] == [1, 2]
    weights = pilot()
    calibration = [at_load(i, weights) for i in range(3)]
    weak = [meter(j, weights) for j in weights]
    assert weak[0] == weak[1] == (Q(9, 2), 0)
    rows = []
    for r, f in zip(source["conditional_words"], cut["openings"], strict=True):
        assert r["opening"] == f["opening"]
        slots = [r["opening"][source["owners"].index(i)] for i in GUARDS]
        d = r["distinct_full_completions"]
        assert d == f["guard_words"] and 4 * d == f["exposed_words"]
        w, m = [
            sum(vals) for vals in zip(*(calibration[x] for x in slots), strict=True)
        ]
        j = [1, 5, 25].index(d)
        assert w == 9 + Q(12, 5) * j and m == Q(3, 10) * j
        port_sum = sum(
            counts[i] * calibration[x][0] for i, x in zip(GUARDS, slots, strict=True)
        )
        rows.append(
            dict(
                guards=slots,
                squared=str(w),
                hits=str(m),
                five_owner_squared=str(w + Q(27, 2)),
                all_guard_ports=str(port_sum),
                exterior_words=f["exposed_words"],
            )
        )
    observed = survey["observed"]
    assert len(rows) == observed["aperture_word_count"] == 12

    def trial(x):
        total = work = hits = escaped = Q(0)
        for r, record in zip(source["conditional_words"], rows, strict=True):
            a, b = r["signs"]
            prob = r["ordinary_weight"] * (x / 72 if a == b else (1 - x) / 60)
            total += prob
            work += prob * Q(record["squared"])
            hits += prob * Q(record["hits"])
            for g, slot in zip(GUARDS, record["guards"], strict=True):
                escaped += (
                    prob
                    * calibration[slot][1]
                    * Q(counts[g], observed["degrees"][str(g)])
                )
        assert total == 1
        return dict(
            squared=str(work), hits=str(hits), exit_given_hit=str(escaped / hits)
        )

    return dict(
        source_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        manifests=source["manifests"],
        readings=rows,
        ordinary=trial(Q(6, 11)),
        held=trial(Q(25, 44)),
        proper_area=None,
        proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
