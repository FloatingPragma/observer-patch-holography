"""Keep the native one-unit ties. Compare quiet, recorded and coherent returns."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import LOADS, charged_write
from ....reciprocal_seam.electric import flux_after, repair_terms
from ...runner import check
from ...source import RUNS, SEED, check_chart
from . import cone, home

RECEIPT = Path(__file__).with_name("result.json")
# Native word order here follows 12,16,0 from tip to central receiver.
ENDS = ((1, 0), (2, 1))


def tie(left, right, f):
    """Compute the actual two-column write including electric shifts."""
    if abs(LOADS[left] - LOADS[right]) != 1:
        raise ValueError("Need distinct neighbouring loads")
    w = np.zeros((4, 2))
    records = [None] * 4
    reverse_f = flux_after(left, right, right, left, f)
    for i, (a, b, field) in enumerate(((left, right, f), (right, left, reverse_f))):
        for (c, d, lout, rout), z in charged_write(a, b).items():
            j = 2 * i + c
            w[j, i] = float(z)
            records[j] = (c, d, lout, rout, flux_after(a, b, lout, rout, field))
    reverse = np.eye(4)[[records.index((c, -d, a, b, k)) for c, d, a, b, k in records]]
    identity = np.eye(4)
    pulse = ((identity + reverse) - 1j * (identity - reverse)) / 2
    return records, w, reverse, w.T @ pulse @ w


def alternatives(a, b, f, mode):
    """The primary strict write keeps both signed collar and coin."""
    d = LOADS[a] - LOADS[b]
    if mode == "one_factor":
        # A double contains the two weak factors. Passing just one can
        # never leave a colour at the endpoint which held the double.
        mode = "quiet" if 6 in (a, b) and {a, b}.intersection({1, 2, 3}) else "coherent"
    if abs(d) != 1 or mode == "quiet":
        return [
            (x.left, x.right, x.flux, x.collar, complex(x.amplitude))
            for x in repair_terms(a, b, f)
        ]
    if mode == "record":
        return [
            (x, y, flux_after(a, b, x, y, f), (c, k), complex(z))
            for (c, k, x, y), z in charged_write(a, b).items()
        ]
    if mode != "coherent":
        raise ValueError(mode)
    _, _, _, u = tie(a, b, f)
    return [(a, b, f, None, u[0, 0]), (b, a, flux_after(a, b, b, a, f), None, u[1, 0])]


def step(psi, edge, mode):
    i, j = ENDS[edge]
    out = defaultdict(complex)
    for (word, fields, level, tape), z in psi.items():
        f = fields[edge]
        terms = alternatives(word[i], word[j], f, mode)
        # None is a diagnostic with no work constraint. Otherwise apply
        # the previous proposal, with the register supplied at 16.
        if level is not None and any(k * k > level + f * f for _, _, k, _, _ in terms):
            terms = [(word[i], word[j], f, None, 1)]
        for x, y, k, mark, amp in terms:
            w = list(word)
            w[i], w[j] = x, y
            links = list(fields)
            links[edge] = k
            remaining = None if level is None else level + f * f - k * k
            out[tuple(w), tuple(links), remaining, tape + (mark,)] += amp * z
    if abs(sum(abs(z) ** 2 for z in out.values()) - 1) > 1e-12:
        raise ArithmeticError("Trial lost weight")
    return out


def run_path(mode, initial, order=(0, 1), word=(6, 1, 0), fields=(3, 2)):
    psi = {(word, fields, initial, ()): 1}
    for k in order:
        psi = step(psi, k, mode)
    hist = defaultdict(float)
    for (w, f, b, _), amp in psi.items():
        if initial is not None:
            assert sum(k * k for k in f) + b == sum(k * k for k in fields) + initial
        hist[w, f, b] += abs(amp) ** 2
    return [
        dict(
            stocks_12_16_0=list(w),
            field_A_B=list(f),
            reserve=b,
            probability=round(float(p), 12),
        )
        for (w, f, b), p in sorted(hist.items())
        if p > 1e-13
    ]


def report(mounted=False):
    source = check_chart(mounted)
    with np.load(RUNS / f"level1-seed{SEED}.npz", allow_pickle=False) as data:
        q = data["electric"][[12, 16, 0], 5].tolist()
        settled = data["primary_rows"][[12, 16, 0], 1].tolist()
    assert q == [-3, 1, 0] and source["home_loads_12_16_0"] == settled == [2, 1, 0]
    modes = ("quiet", "record", "coherent", "one_factor")
    # Three copies per column. The second contact asks what became of the
    # private route information, not just how the first reading was sampled.
    single = {}
    for mode in modes:
        single[mode] = [
            sum(
                t["probability"]
                for t in run_path(
                    mode, None, order=(0,) * n, word=(4, 0, 0), fields=(0, 0)
                )
                if t["stocks_12_16_0"][1] == 4
            )
            for n in range(3)
        ]
    visits, _ = cone.source()
    return dict(
        source=source,
        home=home.run(),
        past=[list(v) for v in visits],
        one_pass={mode: cone.run(alternatives, mode, None) for mode in modes},
        one_pass_empty=cone.run(alternatives, "coherent", 0),
        initial_charges_12_16_0=q,
        archived_final_loads_12_16_0=settled,
        neutral_arrival_16=single,
        isolated_AB={mode: run_path(mode, None) for mode in modes},
        funded_AB={str(b): run_path("coherent", b) for b in (0, 4, 5)},
        reverse_funded_0=run_path("coherent", 0, order=(1, 0)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    result = report(args.mounted)
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        check(result, json.loads(RECEIPT.read_text()))
        print("Tie comparison matches receipt.")
