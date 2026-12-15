"""Check the cost of the reading separately from the price of firing the source."""

import numpy as np

from . import contact, meter, work


def test_recorded_work():
    records = {t: [contact.reports(0, t, n) for n in (0, 1)] for t in meter.STOPS}
    (lo, hi), freq, _ = meter.read(records)
    arms = work.filter_outputs(freq)
    assert len(arms) == 8
    assert abs(sum(np.linalg.norm(v)**2 for v in arms.values()) - 1) < 1e-12
    h = contact.side()
    for v in arms.values():
        reading = work.observe(v)
        assert abs(sum(reading["links"].values()) - 1) < 1e-12
        assert min(reading["signs"]) >= -1e-14
        assert abs(np.vdot(v, h @ v) - reading["weight"]*sum(work.account(reading))) < 1e-12
    result = work.work(freq)
    assert abs(result["preselection_mean"]) < 1e-12
    assert lo < -result["conversion"]-result["field"] < hi
    assert .02586281 < result["both_selected"] < .02586283
    assert .25642177 < result["firing_given_selection"] < .25642178
    assert 1.5696197 < result["readout_cost"] < 1.5696198
    assert .0056982 < result["pulse_cost"] < .0056983
    assert abs(result["selected_mean_change"] - work.explicit_change(freq)) < 1e-12
    assert result["selected_mean_change"] > 2*hi + .025
