"""Audit the exposed Row 30 long-wave records using boundary-phase roots."""

import argparse
import json
from math import acos, asin, atan2, ceil, cos, floor, pi, sin, sqrt, tan
from pathlib import Path

import numpy as np


def corr(counts):
    return ((counts[..., 0] - counts[..., 1]) + (counts[..., 3] - counts[..., 2])) / (2**56)


def within(x, interval):
    return interval[0] <= x <= interval[1]


def boundary_root(n, a, b, rank):
    e1, e2 = tan(b/2)/tan(a/2), -tan(a/2)*tan(b/2)
    lo, hi = 0.0, pi
    for _ in range(53):
        q = (lo + hi)/2
        phase = (n-1)*q + atan2(sin(q), cos(q)-e1) + atan2(sin(q), cos(q)-e2)
        if phase >= rank*pi:
            hi = q
        else:
            lo = q
    return (lo+hi)/2


def b_for(name, scale, a):
    numerator = (1 + 1/(4*(scale+1))) / 16
    if name.startswith("oscillating"):
        numerator = 1/20 if scale%2 else 3/40
    b = a - numerator/scale
    return .75*b if name.startswith("reduced_unlike") else b


def theta_at(q, a, b):
    return 2*asin(sqrt(sin((a-b)/2)**2 + sin(a)*sin(b)*sin(q/2)**2))


def native_period(b):
    private, unlike = 32., 32.5
    tau = b/unlike
    nu = sqrt((private/2)**2 + .25)
    angle = atan2(private*sin(nu*tau/4), 2*nu*cos(nu*tau/4))
    return .125 + tau + 4*(pi-2*angle)/private + 2*pi


def wavelength(counts, step):
    data = corr(counts)
    comparison = data[:, 0].ravel()
    wide = ((data[:, 3] + data[:, 4])/2).ravel()
    numerator = sum(float(p)*float(q) for p, q in zip(comparison, wide, strict=True))
    denominator = sum(float(p)**2 for p in comparison)
    return acos(numerator/denominator)/step


def run(directory):
    archived = json.loads((directory/"records.json").read_bytes())
    answer = {}
    with np.load(directory/"counts.npz", allow_pickle=False) as tape:
        for name, panel in archived["complete_panels"].items():
            L, n = panel["scale"], panel["dimers"]
            a = .125
            b = b_for(name, L, a)
            # The reduced-unlike arm uses the original pulse duration.
            independent_t = native_period(b/.75 if name.startswith("reduced_unlike") else b)
            declared_clock = panel["bench"]["T"] if "T" in panel["bench"] else None
            if declared_clock is not None:
                assert within(independent_t, declared_clock)
            assert n == 32*L*ceil(L/3)
            count_valid = 0
            min_q_shift = pi
            worst_negative = 0
            for lines in panel["complete_held_lines"]:
                rank = lines["boundary"]["boundary_rank"]
                q = boundary_root(n, a, b, rank)
                theta = theta_at(q, a, b)
                assert within(q, lines["raw_ordinary_q"]) and within(theta, lines["physical_phase"])
                center_key = f"{name}|{lines['rank_in_full_temporal_scout']}_"
                clocks = tape[center_key+"time"]
                even = tape[center_key+"even"]
                odd = tape[center_key+"odd"]
                for raw in (clocks, even, odd):
                    assert raw.dtype.kind in "iu" and raw.shape[-1] == 4
                    assert np.all(raw >= 0) and np.all(raw.sum(axis=-1) == 2**56)
                reference, delayed = corr(clocks)
                tag = panel["complete_scout_peak_tags"][lines["rank_in_full_temporal_scout"] - 1]
                delay = floor(pi/(2*tag))
                time_read = acos(delayed/reference)/delay
                assert within(time_read, lines["physical_phase"])
                for raw, envelope in zip((even, odd), lines["two_separate_spatial_q"], strict=True):
                    assert within(wavelength(raw, 2*L), envelope)
                linear_speed_num = sin(a)**2 - (a-b)*sin(a)*cos(a)
                exact_residual = L**2*(theta**2 - (a-b)**2 - linear_speed_num*q**2)/independent_t**2
                assert within(exact_residual, lines["strictly_negative_second_order_enclosure"])
                wrong_q = rank*pi/(n+1)
                wrong_theta = theta_at(wrong_q, a, b)
                assert not within(wrong_q, lines["raw_ordinary_q"])
                assert not within(wrong_theta, lines["physical_phase"])
                min_q_shift = min(min_q_shift, wrong_q-q)
                worst_negative = max(worst_negative, -exact_residual)
                count_valid += 1
            answer[name] = {"verified_clock_and_wave_number_banks": count_valid,
                            "smallest_exact_open_end_wave_number_shift": min_q_shift,
                            "largest_absolute_negative_residue": worst_negative}
    return answer


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    print(json.dumps(run(cli.parse_args().directory.resolve()), indent=2))
