"""Withheld contacts, equal-work control and the four registered frame comparisons."""

import json
from collections import Counter
from pathlib import Path

from . import aperture as a


def test_report():
    result = a.report()
    assert result == json.loads(Path(a.__file__).with_suffix(".json").read_bytes())
    assert result["guarded_histories"] == 448
    assert result["archive_counts"] == [1, 1]
    assert result["cells"] == [
        [u, v, 512, 128 if 2 in (u, v) else 256]
        for u in range(3)
        for v in range(3)
        if (u, v) != (2, 2)
    ]
    assert (
        list(result["projected_squared_7_8_11"].values())
        == [[12, 4, 8], [17, 5, 13]] * 2
    )


def test_same_fields_different_openings_and_terminal_control():
    panel = a.stress.panel()
    _, edges, _ = panel
    cuts = [a.boundary(panel, a.REGIONS[k]) for k in (7, 11)]
    assert cuts == [{8: 0, 11: 1}, {4: 0, 7: 0, 8: 0}]
    samples = Counter()
    for (f, m, t), weight in a.eligibility.histories(panel).items():
        field = {i: v for i, v in enumerate(f) if v}
        if field not in ({4: 3, 10: 4, 14: 3}, {4: 3, 12: 4, 14: 3}):
            continue
        assert sum(v * v for v in f) == 34
        # Terminal readers see both loads on all crossing contacts.
        crossing = tuple(int(all(t[h] == 1 for h in edges[j])) for j in (7, 8, 11))
        counts = tuple(a.count(cut, m) for cut in cuts)
        samples[10 in field, counts, crossing] += weight
    assert samples == {
        (True, (0, 1), (1, 0, 0)): 16,
        (True, (1, 1), (0, 1, 0)): 16,
        (True, (1, 0), (0, 0, 1)): 16,
        (False, (0, 1), (1, 0, 0)): 8,
        (False, (1, 1), (0, 0, 0)): 16,
        (False, (1, 0), (0, 0, 1)): 8,
    }
