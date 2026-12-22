import json

import numpy as np
import pytest

from . import __main__ as experiment


@pytest.fixture(scope="module")
def bank():
    base = experiment.HERE
    return json.loads((base / "bookings.json").read_bytes()), json.loads(
        (base / "results.json").read_bytes()
    )


def test_same_gateway_source_and_split_words(bank):
    stock, results = bank
    previous = json.loads((experiment.gateway.HERE / "results.json").read_bytes())
    assert stock["gateway_preparation"] == previous["source_excerpt"]
    cases = experiment.gateway.paths(stock["gateway_preparation"])
    for name, total in (("neutron", 1), ("proton", 2)):
        _, sites, word, vectors = cases[total]
        assert sites == results["targets"][name]["sites"]
        for c, _ in sites:
            assert all(
                stock["release_rows"][str(c)][k]
                == stock["gateway_preparation"]["rows_hex"][str(c)][k]
                for k in ("internal", "gates")
            )
        steps = experiment.challenge(stock, sites, word)
        u, f = experiment.sequence(steps)
        assert len(steps) == 34 and np.linalg.norm(u - f) < 2e-14
        rng = np.random.default_rng(9)
        v = rng.normal(size=27) + 1j * rng.normal(size=27)
        v /= np.linalg.norm(v)
        direct = v.reshape((3,) * 3)
        for x, y, z in steps:
            direct = np.einsum("ia,jb,kc,abc->ijk", x, y, z, direct)
        np.testing.assert_allclose(direct.ravel(), u @ v, atol=1e-13)
        for k in (4, 16):
            rebuilt = []
            for step in steps:
                roots = [
                    np.linalg.matrix_power(experiment.part(tuple(m.ravel()), k), k)
                    for m in step
                ]
                rebuilt.append(roots)
            np.testing.assert_allclose(experiment.sequence(rebuilt)[0], u, atol=2e-13)


def test_retained_and_unread_checkpoints_have_different_records(bank):
    stock, results = bank
    for total, (_, sites, word, stocks) in experiment.gateway.paths(
        stock["gateway_preparation"]
    ).items():
        if total not in (1, 2):
            continue
        v, s = experiment.gateway.alternating(
            experiment.measure.tensor(stocks).reshape((3,) * 3), 12
        )
        v = v.ravel() / np.linalg.norm(v)
        steps = experiment.challenge(stock, sites, word)
        u, _ = experiment.sequence(steps)
        direct = []
        for k in (1, 4, 16):
            c, nonselective = experiment.monitors(steps, k, v)
            assert abs(c[0] - 1) < 1e-14 and np.max(np.diff(c)) < 1e-12
            assert abs(np.sum(c[:-1] - c[1:]) + c[-1] - 1) < 1e-13
            assert nonselective + 1e-12 >= c[-1]
            direct.append(c[-1])
        assert direct[0] < direct[1] < direct[2]
        # The extra retained substeps have identical endpoints before a read.
        assert direct[-1] > 0.8 and experiment.bit_prob(u @ experiment.D) < 0.2
        assert 0 < s[-1] < 0.05


def test_entrance_counts_and_full_monitor_ledger(bank):
    _, data = bank
    for target in data["targets"].values():
        for lab in target["labs"]:
            for row in lab["holds"].values():
                for cut in row.values():
                    s = cut["source_first_refusals_then_accepted"]
                    assert (
                        sum(s) == experiment.N
                        and sum(cut["accepted_stock"]["yes_no"]) == s[-1]
                    )
            for k, row in lab["monitoring"].items():
                s = row["source_first_refusals_then_accepted"]
                m = row["first_failed_check_then_all_passed"]
                assert sum(s) == experiment.N and sum(m) == s[-1]
                assert len(m) == 34 * int(k) + 1
                assert (
                    sum(row["unmonitored_following_word_given_all_pass"]["yes_no"])
                    == m[-1]
                )
            for tom in lab["polarimeters"].values():
                tags = np.asarray(tom["joint_local_tags"])
                no = np.asarray(tom["first_refusals_by_setting"])
                assert tags.shape == (64, 27) and no.shape == (64, 12)
                assert np.all(tags.sum(axis=1) + no.sum(axis=1) == experiment.N // 64)


def test_connected_phase_sensitivity_and_all_alternatives(bank):
    _, data = bank
    for obj in data["targets"].values():
        for lab in obj["labs"]:
            vals = lab["compact_fragment"]
            for key, t in (
                ("native_herald", 0),
                ("attraction_herald", 0.24),
                ("repulsion_herald", -0.24),
            ):
                lo, hi = vals[key]["phase_per_word"]["intersection"]
                assert lo < t < hi
                if t:
                    assert (lo > 0) == (t > 0) and (hi < 0) == (t < 0)
                else:
                    assert max(-lo, hi) < 0.0022
                for cut in vals[key]["exposures"].values():
                    for k in ("X", "Y"):
                        h = cut[k]["source_first_refusals_then_accepted"]
                        assert (
                            sum(h) == experiment.N
                            and sum(cut[k]["accepted_stock"]["yes_no"]) == h[-1]
                        )
            assert abs(vals["attraction_product"]["exposures"]["4"]["phase"]) < 0.05
            assert lab["polarimeters"]["compensated"]["interval"][0] > 0.988
            assert lab["holds"]["1"]["fixed"]["accepted_stock"]["interval"][1] < 0.17
