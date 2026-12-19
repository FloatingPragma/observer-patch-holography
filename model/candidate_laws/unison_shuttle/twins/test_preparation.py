"""Audit the randomization separately from all inference on observer measurements."""

import json
import numpy as np
from .run import starts, BRANCHES
from .end import HERE, ROOT, PIN, records


def test_neutral_prefix_and_instrument_streams():
    meta = json.loads((ROOT / "manifest.json").read_bytes())
    assert meta["continuations"] == BRANCHES == {"a": None, "b": 9827}
    assert meta["twins_plan"] == records.booking.digest(HERE / "PLAN.md")
    assert records.booking.digest(ROOT / "manifest.json") == PIN
    selected = starts()
    assert list(meta["cases"]) == [
        f"shuttle/L1-{s}/{b}" for level, s in selected for b in BRANCHES
    ]
    expected = []
    for seed in range(840001, selected[-1][1] + 1):
        rng = np.random.default_rng(seed)
        loads = np.array([0, 1, 1, 1, 1, 1, 2])[rng.integers(7, size=80)]
        if np.sum(loads) != 80 or 2 not in loads:
            continue
        expected.append((1, seed))
        ballot = rng.permutation(80)
        first = rng.normal(size=(2, 120))
        rng.normal(size=(42, 4))
        rng.normal(size=120)
        for side, stream in BRANCHES.items():
            path = ROOT / f"shuttle/L1-{seed}/{side}"
            home = json.loads((path / "home.json").read_bytes())
            np.testing.assert_array_equal(loads, home["initial_loads"])
            np.testing.assert_array_equal(ballot, home["ballots"])
            assert home["final_loads"] == [1] * 80
            source = rng if stream is None else np.random.default_rng([seed, stream])
            with np.load(path / "pass.npz") as tape:
                # The common electric signal cancels in every opening difference.
                contrast = tape["lo"] - tape["hi"]
                draws = [first]
                for _ in range(1, len(contrast)):
                    draws.append(source.normal(size=(2, 120)))
                    source.normal(size=(42, 4))
                    source.normal(size=120)
                x, y = np.stack(draws, axis=1)
                np.testing.assert_allclose(
                    contrast, np.sqrt(6) * (x - y), rtol=0, atol=1e-12
                )
    assert selected == expected and len(selected) == 16
