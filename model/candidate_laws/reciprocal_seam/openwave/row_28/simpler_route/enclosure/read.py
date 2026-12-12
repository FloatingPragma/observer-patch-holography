"""Test two matched terminal reads with a strict sign fixed before the word."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...counted_pool import counted as c

HERE = Path(__file__).resolve().parent


def registered_probe():
    """Independent exposure control on the only formed Level 1 grant."""
    run = json.loads((c.RUNS / "manifest.json").read_text())["runs"][0]
    path = c.RUNS / run["archive"]
    assert c.digest(path) == run["archive_sha256"]
    with np.load(path) as archive:
        rows, links, electric = (archive[k] for k in ("primary_rows", "neighbors", "electric"))
    senders = np.flatnonzero((rows[:, 2] == 2) & (rows[:, 22] == 1)).tolist()
    assert senders == [25]
    row = rows[25]
    source = electric[25]
    partner, receiver = (int(links[25, row[i]]) for i in (3, 23))
    assert (partner, receiver) == (66, 27)
    assert int(links[partner, rows[partner, 3]]) == 25
    assert int(source[row[3]]) == -int(electric[partner, rows[partner, 3]])
    assert source[6] + electric[partner, 6] == -3
    chart, trial = int(row[24]), int(row[29])
    length = int(c.tables()[0][chart])
    observed = [int.from_bytes(row[i:i+2].tobytes(), "little") for i in (40, 42)]
    assert observed == [12*(1+i*length) + int(c.COUNTS[trial]) for i in (1, 2)]
    # On alternative trials, only the two exposures change in this reader.
    # The full detector also records stochastic material and hand outcomes.
    exposures = [[12*(1+i*length) + int(label) for i in (1, 2)] for label in c.COUNTS]
    assert len({tuple(e) for e in exposures}) == 4
    return dict(level=run["level"], archive_sha256=run["archive_sha256"],
                sender=25, partner=partner, receiver=receiver,
                recorded_primary_charges=[int(source[6]), int(electric[partner, 6])],
                chart=chart, trial=trial, recorded_exposures=observed,
                simulated_exposures_by_trial={str(i): exposures[i] for i in (0, 1, 25, 2, 3)})


def read():
    prior = (c.HERE / "counted.json").read_bytes()
    record = json.loads(prior)
    assert json.loads(json.dumps(c.result())) == record
    factors = record["fourth_moment_factor_ceil_times_10m_and_chart"]
    h, f = [Q(factors[name]["selected_2"][0], 10**7) for name in ("held", "formed")]
    k = Q(record["births_per_owner_upper"])
    assert h == Q("4.3165614") and f == Q("8.1293572")
    assert c.ln(h) < Q("1.4624592") and c.ln(f/h) < Q("0.6330228")
    finite = 5 * c.ln(Q(200, 99)) / c.N
    assert finite < Q("0.0000001") and k < Q(".051421")
    bound = c.ln(h)/4 + k*c.ln(f/h) + finite
    assert bound < Q(".398166")
    strict = Q(".398166")
    target = c.P
    assert strict / target < Q(".976515")
    assert target - strict > Q(".009576")
    assert (target-strict)/c.ln(2) > Q(".013815")
    alternative = record["ceilings"]["selected_2"]
    selectable = Q(str(alternative["eligible_pool_nats_ceil_per_owner"]))
    assert selectable == Q(".433808") and target < selectable
    assert selectable * (1 - Q(".24513")**2) < target
    assert selectable * (1 - Q(".24512")**2) > target
    return dict(release=record["release"], level202_manifest_sha256=record["level202_manifest_sha256"],
                complete_manifest_sha256=record["complete_manifest_sha256"],
                chart_table_sha256=record["chart_table_sha256"],
                counted_sha256=sha256(prior).hexdigest(), pilot=registered_probe(),
                owners=str(c.N), success_minimum=record["success_minimum"],
                fresh_load_failure_upper="exp(-400)",
                nats_per_owner=dict(target=str(target), fixed_sign_upper=c.ceil6(bound),
                                    selectable_sign_upper=float(selectable),
                                    extra_channel_required_above=0.009576),
                fraction_ceiling_at_zero_lapse=0.976515,
                selectable_sign_full_screen_lapse_upper=0.24513,
                additional_bits_per_owner_above=0.013815)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable the audit assertions")
    print(json.dumps(read(), indent=2))
