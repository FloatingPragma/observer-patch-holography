"""Held predictions from an independently measured cap price on the recorded cell."""
import gzip
import json
from pathlib import Path

import numpy as np

from acquire import EDGES, OFFERS, check_sources, group_receipts, native_banks
from equilibrium import IN_VIEW, complete, maximize, means
from interval import Band, shape, volume_normalized
from material import REFERENCE, lengths, setting
from replay import length_and_spectrum, observed_entropy

HERE = Path(__file__).resolve().parent
STEP = 1 / 40
VOLUME = shape(*map(Band, lengths(*REFERENCE[:3])))[1]


def acquire_pair(arm, streams, rates, spectra):
    panels = []
    for t, rng in zip((-STEP, STEP), streams, strict=True):
        coeff = setting(arm, t)
        _, words = maximize(means(coeff, IN_VIEW))
        p, _ = complete(words, coeff)
        counts, edges = group_receipts(rng, coeff, p, rates, spectra)
        _, bands, *_ = length_and_spectrum({"edges": edges}, {
            "offers": OFFERS, "edges": EDGES, "spectra": [spectra[e] for e in EDGES]})
        volume = shape(*bands)[1]
        if not volume.covers(VOLUME.mid()):
            raise ValueError("unrescaled reconstruction misses ordinary volume")
        panels.append((counts, words, volume_normalized(bands, VOLUME), volume, edges))
    return panels


def slope(pair):
    return (pair[1] - pair[0]) / (2 * STEP)


def entropy_slope(panels):
    return slope([observed_entropy(counts, words) for counts, words, _, _, _ in panels])


def run():
    topology = check_sources()
    spectra, rates, _ = native_banks()
    results, records = [], []
    for seed in (266401, 266402):
        streams = [np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(6)]
        cap = acquire_pair("pole", streams[:2], rates, spectra)
        price = -entropy_slope(cap) / slope([p[2] for p in cap])
        station = {"seed": seed, "cap_price": price.pair()}
        for name, arm, streams_for_arm in (
                ("held_cap_control", "pole", streams[2:4]), ("held_belt", "belt", streams[4:])):
            held = acquire_pair(arm, streams_for_arm, rates, spectra)
            predicted = -price * slope([p[2] for p in held])
            # Freeze the prediction before reading either held entropy histogram.
            measured = entropy_slope(held)
            residual = measured - predicted
            if name == "held_cap_control":
                assert residual.covers(0)
            else:
                assert residual.high < 0
            station[name] = {"predicted_entropy_slope": predicted.pair(),
                             "observed_entropy_slope": measured.pair(),
                             "observed_minus_predicted": residual.pair(),
                             "raw_volume": [p[3].pair() for p in held]}
            records.append({"seed": seed, "arm": name, "signed_panels": [{"words": p[0], "edges": p[4]} for p in held]})
        records.append({"seed": seed, "arm": "cap_calibration", "signed_panels": [{"words": p[0], "edges": p[4]} for p in cap]})
        results.append(station)
    return {"topology": topology, "step": STEP, "stations": results}, records


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result, records = run()
    rendered = json.dumps(result, indent=2) + "\n"
    if args.write:
        (HERE / "held_transfer.json").write_text(rendered)
        (HERE / "held_transfer_counts.json.gz").write_bytes(
            gzip.compress(json.dumps(records, separators=(",", ":")).encode(), mtime=0))
    else:
        assert json.loads((HERE / "held_transfer.json").read_text()) == result
        assert json.loads(gzip.decompress((HERE / "held_transfer_counts.json.gz").read_bytes())) == records
    print(rendered)
