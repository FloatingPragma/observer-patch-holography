"""Replay the two-core crossings, every public history and same-sector sign readings."""

import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    source,
)
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.__main__ import (
    load_sources,
    timed,
)
from . import instrument

HERE = Path(__file__).resolve().parent
SHOTS = 2**26
TAIL = 0.01 / (2 * 4096)
SEEDS = (732031, 732047)


def ci(k, n, signed=False):
    if n == 0:
        return None
    lo = 0.0 if k == 0 else float(beta.ppf(TAIL, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.isf(TAIL, k + 1, n - k))
    if signed:
        lo, hi = 2 * lo - 1, 2 * hi - 1
    return [math.floor(lo * 1e8) / 1e8, math.ceil(hi * 1e8) / 1e8]


def acquire(rng, conditional, keep):
    labels = list(conditional)
    p = np.array([conditional[word] for word in labels])
    p = np.maximum(0.0, p)
    one = math.sqrt(keep)
    rejected_both, left_only, right_only, accepted = rng.multinomial(
        SHOTS, [(1 - one) ** 2, one * (1 - one), one * (1 - one), keep]
    ).tolist()
    drawn = rng.multinomial(accepted, p / p.sum())
    return {
        "neither_source": rejected_both,
        "left_source_only": left_only,
        "right_source_only": right_only,
        **dict(zip(labels, drawn.tolist(), strict=True)),
    }


def summarize(hits, kind):
    accepted = sum(n for w, n in hits.items() if "/" in w)
    arrival = sum(n for w, n in hits.items() if "/" in w and not w.endswith("/stay"))
    result = {
        "both_source_heralds": accepted,
        "three_moves": arrival,
        "route_probability": ci(arrival, accepted),
        "per_original_pair": ci(arrival, SHOTS),
    }
    if kind == "bell":
        passed = sum(n for w, n in hits.items() if w.endswith("/pass"))
        result["joint_bell_passes"] = passed
        result["joint_bell_interval"] = ci(passed, arrival)
        return result
    signed = {}
    for prep in ["+++11"] if kind == "identical" else ["+++11", "++-11"]:
        term = [
            (w.rsplit("/", 1)[-1][:3], n)
            for w, n in hits.items()
            if w.startswith(prep + "/") and not w.endswith("/stay")
        ]
        bright = sum(n for word, n in term if word[-1] == "+")
        total = sum(n for _, n in term)
        signed[prep] = {
            "plus": bright,
            "minus": total - bright,
            "X_or_Y": ci(bright, total, signed=True),
        }
    result["prepared_sign_bank"] = signed
    return result


def run():
    excerpt, contrast, words = load_sources()
    _, raw, modes, _, _ = source(excerpt, 4, contrast)
    keep = float(abs(np.vdot(modes[:, 1], raw)) ** 4)
    refs = {}
    for name, edges in (
        ("forward", instrument.FORWARD),
        ("reverse", instrument.FORWARD[::-1]),
    ):
        for kind in ("bell", "identical", "opposite"):
            arms = (
                ("home", "crossed", "fresh")
                if kind == "bell"
                else ("registered", "odd_contact")
            )
            for arm in arms:
                for angle in (0,) if kind == "bell" else (0, 1):
                    key = f"{name}/{kind}/{arm}/{angle}"
                    law = instrument.outcomes(
                        kind, modes, edges, arm, angle * math.pi / 2
                    )
                    reversed_phase = instrument.outcomes(
                        kind, modes, edges, arm, angle * math.pi / 2, math.pi
                    )
                    if (
                        set(law) != set(reversed_phase)
                        or max(abs(v - reversed_phase[k]) for k, v in law.items())
                        > 2e-14
                    ):
                        raise ValueError(
                            "First public which-site flag left a phase in the final data"
                        )
                    refs[key] = law
    labs, raw_banks = [], []
    for seed, word in zip(SEEDS, words, strict=True):
        rng = np.random.default_rng(seed)
        bank = {label: acquire(rng, p, keep) for label, p in refs.items()}
        labs.append(
            {
                "seed": seed,
                "clock_stops": timed(word),
                "banks": {k: summarize(v, k.split("/")[1]) for k, v in bank.items()},
            }
        )
        raw_banks.append(bank)
    payload = json.dumps(raw_banks, separators=(",", ":"), allow_nan=False).encode()
    result = {
        "schema": "mv.ow07.retained-two-core.v1",
        "shots_per_setting": SHOTS,
        "source_port": 4,
        "triangle": list(instrument.FACE),
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "raw_sha256_uncompressed": sha256(payload).hexdigest(),
        "confidence": 0.99,
        "labs": labs,
    }
    return result, payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--write", action="store_true")
    arg = parser.parse_args()
    result, raw = run()
    receipt = HERE / "results.json"
    banks = HERE / "history_counts.json.gz"
    if arg.check:
        if (
            json.loads(receipt.read_bytes()) != result
            or gzip.decompress(banks.read_bytes()) != raw
        ):
            raise SystemExit("Two-core retained-stock records differ from replay")
    else:
        receipt.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
        banks.write_bytes(gzip.compress(raw, mtime=0))
    print(
        "Both stations reproduced every acquisition and the sharp-sector phase check on both routes."
    )


if __name__ == "__main__":
    main()
