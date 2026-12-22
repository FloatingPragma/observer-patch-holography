import json

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra import campaign, persistence


def _fixture():
    t = np.arange(1, 1124)
    w = (np.arange(5)[:, None] + 0.5) * 0.072
    return dict(level=3, seed=1, passes=len(t), train=64,
                receipts={key: dict(active_sha256="abc") for key in ("first", "last")},
                reports=dict(rate=np.cos(w*(t-0.5)), close=np.sin(w*t)))


def test_undamped_and_decay_controls():
    row = _fixture()
    stable = persistence.audit([row])
    json.dumps(stable, allow_nan=False)
    assert stable["summary"]["passed"] == 5
    assert all(item["complete"] == 1 for item in stable["by_degree"])
    plain = stable["trials"][0]["profiles"][0]
    assert stable["by_degree"][0]["tau_writes_min"] == pytest.approx(
        0.5/max(plain[k]["decay"]["gamma_max"] for k in ("rate", "close"))
    )
    # Add an amplitude e-fold over the held window to one detector only.
    t = np.arange(row["passes"] - row["train"])
    row["reports"]["close"][0, row["train"]:] *= np.exp(-t/len(t))
    changed = persistence.audit([row])
    assert changed["summary"]["passed"] == 4
    assert changed["by_degree"][0]["any"] == 0
    assert changed["trials"][0]["profiles"][0]["close"]["theta"] == plain["close"]["theta"]


def test_bound_covers_unknown_phase_and_nearby_frequency():
    t = np.arange(703)
    for phase in np.arange(0, 6, 0.27):
        for w in (0.098, 0.1, 0.102):
            for gamma in (0.0, 0.0002, 0.004):
                signal = np.exp(-gamma*t) * np.cos(w*t + phase)
                # Worst-sign multiplicative residuals at the endpoints.
                y = signal / np.where(t < 351, 1.05, 0.95)
                assert persistence._decay(y, 0.1)["gamma_max"] >= gamma


def test_no_missing_or_silent_history_is_evidence():
    row = _fixture()
    row["reports"]["close"][:] = 0
    assert persistence.audit([row])["summary"]["passed"] == 0
    with pytest.raises(ValueError, match="duplicate"):
        persistence.audit([row, row])
    row["receipts"]["last"]["active_sha256"] = "bad"
    with pytest.raises(ValueError, match="different"):
        persistence.audit([row])


def test_archive_replay():
    log, tape, receipts = receive.both(1804)
    row = dict(campaign.read(log, tape, receipts), level=3, seed=1804)
    row.pop("fits")
    row.pop("lines")
    result = persistence.audit([row])
    assert result["summary"]["long_enough"] == 2
    assert [m["ell"] for m in result["trials"][0]["profiles"] if m["passed"]] == [3, 4]


def test_two_cycles_free_phase():
    # A raw Fourier maximum can be off by more than one padded grid step.
    t = np.arange(287)
    theta = 0.04610725
    w, _, err = persistence._window(np.sin(theta*t + 2.99))
    assert w == pytest.approx(theta, rel=1e-6)
    assert err < 1e-6
