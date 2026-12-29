"""Send two spatial tag words before the separately calibrated energy words."""

import argparse
import gzip
import json
from pathlib import Path
from random import Random
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
LABELS = ("red", "higher", "level 5", "level 6")


def coherent_words():
    def normalized(output, shape):
        norm = np.sqrt(sum(np.vdot(v, v).real for v in output.values()))
        return {ell: v / norm for ell, v in output.items()}, shape

    packets = LAB["exposures"](sensor=normalized)
    target, shape = packets["higher"]
    first, second = (packets[s][0] for s in ("level 5", "level 6"))
    a, b = 7, 319
    ratio = target[0][b] / target[0][a]
    c = -(first[0][b] - ratio * first[0][a]) / (second[0][b] - ratio * second[0][a])
    joined, _ = normalized({ell: first[ell] + c * second[ell] for ell in first}, shape)
    gain = abs(target[0][a] / joined[0][a]) ** 2
    assert 2.30 < c.real < 2.32 and 0.12 < c.imag < 0.14 and 1.36 < gain < 1.37
    # A fifth, withheld word reads the independent tap at bin 160.
    words = LAB["encode"](joined, shape, tap_gains=gain)
    return [words[k] for k in (3, 6, 1, 2, 5)]


def collect():
    rng = Random(3432)
    settings = [(s, offset) for s in LABELS for offset in (-0.5, -0.25, 0.25, 0.5)]
    rng.shuffle(settings)
    gains = [0.55 + 0.07 * i for i in range(len(settings))]
    rng.shuffle(gains)
    coded, key = {}, {}
    for i, ((label, offset), gain) in enumerate(zip(settings, gains, strict=True)):
        name = f"exposure {i + 1:02d}"
        result = LAB["exposures"](detune=offset, tap_gains=gain)[label]
        coded[name] = [result[k] for k in (3, 6, 1, 2)]
        key[name] = dict(source=label, gammaOffset=offset, commonGain=gain)
    # A separately declared control changes only the last aperture's gain.
    last = LAB["exposures"](tap_gains=[1, 1, 1, 1.1])["level 6"]
    coded["independent gain"] = [last[k] for k in (3, 6, 1, 2)]
    dark = LAB["exposures"]()["pump off"]
    coded["dark"] = [dark[k] for k in (3, 6, 1, 2)]
    original = json.loads((HERE.parents[2] / "books.json").read_bytes())["arms"]
    # Four separately normalized outputs, one fifth-level and three sixth-level.
    # The common analog meter gains and averages before the first conversion.
    signals = LAB["exposures"](tap_gains=2.4, analog=True)
    mixed = [
        round((signals["level 5"][k] + 3 * signals["level 6"][k]) / 4)
        for k in (3, 6, 1, 2)
    ]
    two_tone = coherent_words()
    data, mixtures, coherent = {}, {}, {}
    for level in (4, 202):
        (prior,) = [
            r["books"]
            for r in original
            if r["level"] == level and r["label"] == "original"
        ]
        data[str(level)] = {
            name: LAB["capture"](level, words, prior) for name, words in coded.items()
        }
        mixtures[str(level)] = LAB["capture"](level, mixed, prior)
        coherent[str(level)] = LAB["capture"](level, two_tone, prior)
    return data, key, mixtures, coherent


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books, key, mixtures, coherent = collect()
    for name, content in (
        ("books.json.gz", books),
        ("drive-key.json", key),
        ("mixture.json.gz", mixtures),
        ("two-tone.json.gz", coherent),
    ):
        raw = json.dumps(content, sort_keys=True, indent=2).encode() + b"\n"
        path = HERE / name
        if args.record and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0) if name.endswith(".gz") else raw)
        saved = path.read_bytes()
        assert (gzip.decompress(saved) if name.endswith(".gz") else saved) == raw
    print(
        "Shifted drives, common and unmatched gains, and dark readings reproduced at both levels."
    )
