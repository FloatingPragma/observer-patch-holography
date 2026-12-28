"""Read signed optical records and compare them with independently calibrated bands."""

import base64
from hashlib import sha256
import json
from pathlib import Path
import sys
import zlib

import numpy as np
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bands import predict
from read import decode, read_all


def load(name):
    return json.loads((HERE / name).read_bytes())


def compare_unlabelled_books(record):
    def reader_input(page):
        return {key: page[key] for key in ("compactBook", "gateEnd", "frameEntries")}

    for level in (4, 202):
        arms = {a["label"]: a for a in record["arms"] if a["level"] == level}
        for observer, prefix_length in (("Ada", 6150), ("Bea", 14352)):
            pages = [reader_input(arms[arm]["books"][observer])
                     for arm in ("original", "doubled", "grating also doubled")]
            assert all(page["gateEnd"] == prefix_length for page in pages)
            prefixes = [zlib.decompress(base64.b64decode(page["compactBook"]))[:prefix_length]
                        for page in pages]
            assert prefixes[0] == prefixes[1] == prefixes[2]
            original, doubled, rescaled = map(decode, pages)
            assert len(original) == len(doubled) == 28 and original == rescaled
            assert sum(a != b for a, b in zip(original, doubled)) == 16


def recorded_peaks(codes):
    values = codes.astype(float) / 32767
    window = np.hanning(len(values))
    amplitude = 2 * abs(np.fft.rfft((values - values.mean()) * window)) / window.sum()
    maxima, _ = find_peaks(amplitude, prominence=0.0005, distance=5)
    peaks = {}
    for index in maxima:
        lo, mid, hi = np.log(amplitude[index-1:index+2])
        offset = 0.5 * (lo-hi) / (lo-2*mid+hi)
        assert abs(offset) <= 0.5
        peaks[int(index)] = (index + offset) / len(values)
    return peaks


def spectral_pages(bands):
    tapes = load("signed-pages.json")
    saved = load("spectrum.json")
    for case in load("concrete-spectrum.json"):
        readings = []
        for name in ("Ada", "Bea"):
            desc = case["views"][name]
            digest = desc["signedPageSHA256"]
            raw = zlib.decompress(base64.b64decode(tapes[digest]))
            assert sha256(raw).hexdigest() == digest
            page = np.frombuffer(raw, dtype=[("dt", "u1"), ("sample", "<i2")])
            assert len(page) == case["checkedSamples"] == 131072
            dt = page["dt"]
            assert dt[0] == 0 and np.all(dt[1:] > 0)
            assert int(dt.sum()) == desc["last"] - desc["first"]
            readings.append(page["sample"])
        assert np.array_equal(*readings)
        peaks = recorded_peaks(readings[0])
        expected, = [row for row in saved["lookup"]
                     if (row["level"],row["source"]) == (case["level"],case["arm"])]
        assert len(peaks) == expected["allPeakCount"]
        for chamber, intervals in bands.items():
            actual = {str(n): [i for i, f in peaks.items() if a <= f <= b]
                      for n, (a,b) in intervals.items()}
            assert actual == expected["binsInPredictedBands"][chamber]
        if case["arm"] == "fillable":
            assert expected["binsInPredictedBands"]["original"] == {
                "3":[6828], "4":[9217], "5":[10323], "6":[10924]}
    assert not recorded_peaks(np.zeros(131072,dtype=np.int16))


def run():
    books = load("books.json")
    compare_unlabelled_books(books)
    calibrated = read_all(books)
    assert json.loads(json.dumps(calibrated)) == load("results.json")["readings"]
    bands = {r["label"]: predict(r) for r in calibrated
             if r["level"] == 202 and r["label"] in ("original","doubled")}
    spectral_pages(bands)
    for stop in load("aperture.json")["tests"]:
        target = [1,0,0] if stop["candidate"] == "alias" else [1,1,0]
        for name in ("Ada","Bea"):
            assert decode(stop["acquired"]["books"][name]) == target
    for arm in load("nodes.json")["arms"]:
        books = arm["native"]["books"]
        codes = decode(books["Ada"])
        assert codes == decode(books["Bea"])
        for i,n in enumerate((1,3,4)):
            upright = np.array(codes[8*i:8*i+4])
            assert np.array_equal(upright, -np.array(codes[8*i+4:8*i+8]))
            signs = np.sign(upright * np.sign(upright[0])).tolist()
            assert signs == arm["phaseSigns"][str(n)]
    evidence = load("source-frames.json")
    for frame in evidence["frames"]:
        book = frame["localBooks"]["Bea"]
        debits = sum((w & 7) < 3 for w in book)
        counted = 1 + (frame["enrolledDoor"]-frame["firstDoorOnFrame"])%3
        assert counted == debits and frame["peerCredit"]-counted == frame["reading"]
        assert len(book)-2*debits == frame["reading"] == int(frame["arm"] == "fillable")
        assert len(book)-debits == frame["peerCredit"]
    assert len(evidence["exposures"]) == 8
    for row in evidence["exposures"]:
        assert row["priorInput"] == row["inferredInput"]
        assert all(row[who+"KnewAt"] < row[who]["first"] for who in ("Ada","Bea"))
    assert all(c["netRetention"] == [1,0] for c in evidence["hiddenGrantControl"])
    rival = load("tail.json")
    assert rival["sameImpulseCodes"] == 28
    assert list(map(len, rival["withinRegisteredBands"].values())) == [2,0,1,0]
    print("Two independent readers, both aperture controls, four spectral bins and two node patterns")


if __name__ == "__main__":
    run()
