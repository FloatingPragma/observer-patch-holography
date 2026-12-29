"""Assign the first two spatial words, cross-check the energy, then open the drive key."""

from base64 import b64decode, b64encode
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy
import zlib

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "read.py"))
LABELS = LAB["LABELS"]


def ratio_interval(ref, far):
    if ref <= 1:
        return None
    corners = [F(far + error, ref + denom) for error in (-1, 1) for denom in (-1, 1)]
    return min(corners), max(corners)


def boundaries(training):
    ordered = sorted(
        (F(words[6], words[3]), label) for label, words in training.items()
    )
    edges = [(a[0] + b[0]) / 2 for a, b in zip(ordered, ordered[1:])]
    labels = [s for _, s in ordered]
    return edges, labels


def classify(words, edges, labels):
    interval = ratio_interval(*words)
    if interval is None:
        return None
    lo, hi = interval
    if any(lo <= edge <= hi for edge in edges):
        return None
    return labels[sum(edge < lo for edge in edges)]


def prefix_tag(page, edges, labels):
    cut = page["gateEnd"] + (2 + 2 * 24) * page["frameEntries"]
    assert cut == page["wordCompleteEntries"][1]
    raw = zlib.decompress(b64decode(page["compactBook"]))
    prefix = dict(page, compactBook=b64encode(zlib.compress(raw[:cut])))
    two_words = LAB["PREVIOUS"]["decode"](prefix)
    assert len(two_words) == 2
    return classify(two_words, edges, labels), two_words


def energy(code, reference):
    coeff = ((F("255.12"), F("256.76")), (F("-16.15"), F("-15.85")))
    terms = []
    for i, c in enumerate(coeff, 1):
        d = F(code[i - 1] - reference[i], LAB["GAIN"][i])
        e = F(2, LAB["GAIN"][i])
        terms.append(LAB["times"]((d - e, d + e), c))
    return LAB["add"](*terms)


def audit():
    # Read the four calibration exposures and their independent spatial energy intervals.
    enrolled = LAB["open_books"]("books.json.gz")
    energy_ranges = LAB["audit"]()[0]
    held = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(held) == {"4", "202"}
    mixtures = json.loads(gzip.decompress((HERE / "mixture.json.gz").read_bytes()))
    coherent = json.loads(gzip.decompress((HERE / "two-tone.json.gz").read_bytes()))
    assert set(mixtures) == set(coherent) == set(held)
    predictions, controls, ambiguity = {}, [], []
    for level in ("4", "202"):
        assert set(held[level]) == {f"exposure {i:02d}" for i in range(1, 17)} | {
            "dark",
            "independent gain",
        }
        for name in ("Ada", "Bea"):
            decode = LAB["PREVIOUS"]["decode"]
            samples = {s: decode(enrolled[level][s]["books"][name]) for s in LABELS}
            ref = decode(enrolled[level]["p reference"]["books"][name])
            edges, labels = boundaries(samples)
            for s, words in samples.items():
                assert classify([words[3], words[6]], edges, labels) == s
            for trial, pages in held[level].items():
                page = pages["books"][name]
                dates = LAB["CLOCK"](page)["read"]
                assert len(dates) == 4 and dates[0] < dates[1] < dates[2] < dates[3]
                tag, prefix = prefix_tag(page, edges, labels)
                words = decode(page)
                assert len(words) == 4 and words[:2] == prefix
                if trial == "dark":
                    assert words == [0] * 4 and tag is None
                    continue
                gap = energy(words[2:], ref)
                matches = [
                    s
                    for s, (lo, hi) in energy_ranges.items()
                    if max(lo, gap[0]) <= min(hi, gap[1])
                ]
                assert len(matches) == 1
                if trial == "independent gain":
                    controls.append((tag, matches[0]))
                    continue
                assert tag == matches[0]
                if trial in predictions:
                    assert predictions[trial] == tag
                predictions[trial] = tag
            for bank, synthesized in ((mixtures, False), (coherent, True)):
                page = bank[level]["books"][name]
                tag, prefix = prefix_tag(page, edges, labels)
                assert tag == "higher"
                words = decode(page)
                assert words[:2] == prefix
                dates = LAB["CLOCK"](page)["read"]
                assert dates[1] < dates[2]
                measured = energy(words[2:4], ref)
                assert measured[0] > energy_ranges[tag][1]
                if synthesized:
                    assert len(words) == 5 and prefix == [
                        samples[tag][3],
                        samples[tag][6],
                    ]
                    assert abs(words[4] - samples[tag][5]) > 2
                else:
                    assert len(words) == 4
                ambiguity.append((prefix, measured, words[4:]))
    assert controls == [("level 5", "level 6")] * 4
    assert ambiguity == ambiguity[:2] * 4
    assert len(predictions) == 16 and all(
        list(predictions.values()).count(s) == 4 for s in LABELS
    )
    # Unseal only after all four local reads and every energy cross-check.
    key = json.loads((HERE / "drive-key.json").read_bytes())
    assert set(predictions) == set(key)
    assert all(predictions[i] == setting["source"] for i, setting in key.items())
    assert len({r["commonGain"] for r in key.values()}) == len(key)
    for s in LABELS:
        assert {r["gammaOffset"] for r in key.values() if r["source"] == s} == {
            -0.5,
            -0.25,
            0.25,
            0.5,
        }
    return samples, edges, labels, predictions, controls[0], ambiguity[:2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    samples, edges, labels, tags, control, examples = audit()
    for s in labels:
        r = ratio_interval(samples[s][3], samples[s][6])
        print(s, "enrolled far/reference interval", *(float(x) for x in r))
    print(
        "Four levels identified across all",
        len(tags),
        "new settings at both sphere levels.",
    )
    print("Far gain +10%, tag and independent energy:", *control)
    for prefix, gap, extra in examples:
        print(
            "Two-component preparation:",
            prefix,
            "spatial energy",
            *(float(v) for v in gap),
            "additional tap",
            extra,
        )
