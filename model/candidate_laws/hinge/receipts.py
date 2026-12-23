"""What the kept cells of an exact run read, and at which rates their readings turn.

    python -m model.candidate_laws.hinge.receipts runs/level-06/hinge-321

Input: the integer receipts of the kept homes (`words.bin`, written by
`run.py`). A home's reading in round t is the mean of its three receipts.
The integers grow by a factor of three a round, so the reading is divided
by 3^t. That division is exact up to the last rounding to a 64-bit number,
which happens once per reading and after all integer arithmetic.

Output: for every kept home the share of its readings' power at each rate
of turning (degrees per round), from a Fourier transform of the series.
The transform is floating-point analysis of exact records. The file states
which homes sit beside a five-home corner and which sit far from all twelve.

The settled signs predict the rates a reading can show. A regular screen of
six-home corners under the rule "every vote +1" allows turns up to 54.74
degrees and from 125.26 degrees a round, and nothing between. A reading that
turns at a rate inside that gap needs something to hold on to.
"""

import json
import sys
from pathlib import Path

import numpy as np

from .analysis import hops
from .records import read_words
from .screen import Screen

EDGE = float(np.degrees(np.arcsin(np.sqrt(6) / 3)))  # 54.7356 degrees: top of the band on a regular screen, hinge rule


def readings(folder):
    """Mean of the three receipts over 3^t for every kept home and round, as 64-bit numbers."""
    words = read_words(folder)
    rounds = max(words)
    out = np.empty((len(words[0]), rounds + 1))
    for t in range(rounds + 1):
        scale = 3 ** (t + 1)  # three receipts in the mean, and 3^t for the growth
        out[:, t] = [(int(a) + int(b) + int(c)) / scale for a, b, c in words[t]]
    return out


def spectrum(series, pad=8):
    """Power of each home's readings at every rate of turning, with a Hann window."""
    n = series.shape[1]
    window = np.hanning(n)
    centred = series - series.mean(axis=1, keepdims=True)
    power = np.abs(np.fft.rfft(centred * window, n * pad, axis=1)) ** 2
    degrees = np.arange(power.shape[1]) * 360.0 / (n * pad)
    return degrees, power


def analyse(folder, margin=0.6):
    folder = Path(folder)
    summary = json.loads((folder / "summary.json").read_text())
    screen = Screen(summary["level"])
    who = np.load(folder / "observers.npy")
    five = np.nonzero(screen.ring_size == 5)[0]
    beside = np.nonzero(np.isin(screen.homes, five).any(axis=1))[0]
    distance = hops(screen, beside)[who]
    series = readings(folder)
    rounds = series.shape[1] - 1
    degrees, power = spectrum(series)
    resolution = 360.0 / (rounds + 1) * 2  # width of the Hann main lobe, in degrees
    gap = (degrees > EDGE + margin) & (degrees < 180 - EDGE - margin)
    share = power[:, gap].sum(axis=1) / power.sum(axis=1)
    peak = degrees[gap][np.argmax(power[:, gap], axis=1)]
    near = distance == 0
    far = distance >= max(8, int(distance.max() * 0.5))
    result = dict(
        run=f"level-{summary['level']:02d}/{summary['rule']}-{summary['seed']}", level=summary["level"],
        rule=summary["rule"], rounds=rounds, kept_homes=len(who), band_top_degrees=round(EDGE, 4),
        gap_degrees=[round(EDGE + margin, 3), round(180 - EDGE - margin, 3)], lobe_width_degrees=round(resolution, 3),
        beside_a_five_home_corner=dict(
            homes=int(near.sum()), share_of_power_in_gap=[float(share[near].min()), float(np.median(share[near])), float(share[near].max())],
            strongest_rate_in_gap_degrees=[float(peak[near].min()), float(np.median(peak[near])), float(peak[near].max())],
        ),
        far_from_all_twelve=dict(
            homes=int(far.sum()), least_hops=int(distance[far].min()) if far.any() else None,
            share_of_power_in_gap=[float(share[far].min()), float(np.median(share[far])), float(share[far].max())] if far.any() else None,
        ),
        note="exact integer receipts, divided by 3^t and rounded once; the Fourier transform is floating-point analysis",
    )
    out = folder / "analysis"
    out.mkdir(exist_ok=True)
    np.savez_compressed(out / "receipts.npz", homes=who, hops_from_five_home_corner=distance, readings=series, share_in_gap=share, peak_in_gap=peak)
    (out / "receipts.json").write_text(json.dumps(result, indent=1))
    return result


def analyse_cap(folder, margin=0.6):
    """The same reading for the groups of a cap run: homes around the five-home corner and homes far from it."""
    from .cap import Cap

    folder = Path(folder)
    summary = json.loads((folder / "summary.json").read_text())
    small = Cap(16)  # homes are numbered ring by ring, so a small cap names the central homes of any cap
    touching = np.nonzero((small.homes == 0).any(axis=1))[0]
    from_centre = small.hops(touching, 40)
    result = dict(run=f"cap-{summary['cap_rings']:05d}/{summary['rule']}-{summary['seed']}", rule=summary["rule"],
                  cap_rings=summary["cap_rings"], band_top_degrees=round(EDGE, 4), groups={},
                  note="exact integer receipts, divided by 3^t and rounded once; the Fourier transform is floating-point analysis")
    out = folder / "analysis"
    out.mkdir(exist_ok=True)
    for group in sorted(p for p in folder.iterdir() if (p / "words.json").exists()):
        who = np.load(group / "observers.npy")
        series = readings(group)
        degrees, power = spectrum(series)
        gap = (degrees > EDGE + margin) & (degrees < 180 - EDGE - margin)
        share = power[:, gap].sum(axis=1) / power.sum(axis=1)
        peak = degrees[gap][np.argmax(power[:, gap], axis=1)]
        ring = np.floor(np.sqrt(who / 5)).astype(int) + 1  # the ring of corners a home reaches out to
        entry = dict(homes=len(who), rounds=series.shape[1] - 1, rings=[int(ring.min()), int(ring.max())],
                     lobe_width_degrees=round(720.0 / series.shape[1], 3),
                     share_of_power_in_gap=[float(share.min()), float(np.median(share)), float(share.max())],
                     strongest_rate_in_gap_degrees=[float(peak.min()), float(np.median(peak)), float(peak.max())])
        if group.name == "centre":
            hops = from_centre[who]
            entry["by_hops_from_the_five_home_corner"] = {
                int(h): [float(share[hops == h].min()), float(np.median(share[hops == h])), float(share[hops == h].max())] for h in np.unique(hops)
            }
        result["groups"][group.name] = entry
        np.savez_compressed(out / f"receipts-{group.name}.npz", homes=who, readings=series, share_in_gap=share, peak_in_gap=peak)
    (out / "receipts.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    for folder in sys.argv[1:]:
        cap = (Path(folder) / "summary.json").exists() and "cap_rings" in json.loads((Path(folder) / "summary.json").read_text())
        print(json.dumps(analyse_cap(folder) if cap else analyse(folder)), flush=True)
