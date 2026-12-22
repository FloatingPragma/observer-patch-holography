"""Infer native sector relations from the public duration to the first negative mark."""

import gzip
import hashlib
import json
import math
from pathlib import Path
import struct

from consensus import information, parity

HERE = Path(__file__).resolve().parent


def geometric(p, cap):
    return [p * (1 - p) ** k for k in range(cap)] + [(1 - p) ** cap]


def read():
    record = json.loads((HERE / "waiting.json").read_bytes())
    if (
        record["design_sha256"]
        != hashlib.sha256((HERE / "CLOCK_DESIGN.md").read_bytes()).hexdigest()
    ):
        raise ValueError("Registered clock test changed")
    cap = record["max_comparisons"]
    trials = record["trials"]
    radius = math.sqrt(math.log(16 / 0.01) / (2 * trials))
    banks = {}
    for seed, lab in record["banks"].items():
        rows = {}
        for kind, hists in lab.items():
            gap = 0
            for p, h in zip((1 / 3, 1 / 2), hists):
                wanted = (
                    geometric(p, cap)
                    if kind == "fresh"
                    else [p, *([0] * (cap - 1)), 1 - p]
                )
                if len(h) != cap + 1 or sum(h) != trials:
                    raise ValueError("Lost censored trials")
                cum = expect = 0
                for obs, ref in zip(h, wanted):
                    cum += obs / trials
                    expect += ref
                    gap = max(gap, abs(cum - expect))
            if gap > radius:
                raise ValueError("First observed mark rejects the proposed clock")
            rows[kind] = {
                "measured_nats_per_interface": information(*hists),
                "cdf_deviation": gap,
                "censored_by_parity": [h[-1] for h in hists],
            }
        banks[seed] = rows
    data = gzip.decompress((HERE / "gate-records.bin.gz").read_bytes())
    boards = {}
    at = 0
    for lev in (0, 1, 2, 6):
        n, m = struct.unpack_from("<II", data, at)
        at += 8
        h = [[0] * 9 for _ in range(2)]
        for _, _, s, word in struct.iter_unpack("<IIBB", data[at : at + 10 * m]):
            # The stored chronological comparison signs are least significant bit first.
            outcome = (word & -word).bit_length() - 1 if word else 8
            h[parity(s)][outcome] += 1
        boards[lev] = {
            "cells": n,
            "histograms_equal_then_unlike": h,
            "balanced_information_nats_per_gateway": information(*h),
        }
        at += 10 * m
    exact = information(geometric(1 / 3, cap), geometric(0.5, cap))
    tail = 0.5 * ((2 / 3) ** cap + 0.5**cap)
    return {
        "whole_formation": boards,
        "laboratories": banks,
        "cdf_simultaneous_99_bound": radius,
        "capped_information_per_triangle": 1.5 * exact,
        "unlimited_excess_over_cap_upper_per_triangle": 1.5 * tail * math.log(2),
        "native_mean_bookings_before_stop_equal_then_unlike": [3, 2],
    }
