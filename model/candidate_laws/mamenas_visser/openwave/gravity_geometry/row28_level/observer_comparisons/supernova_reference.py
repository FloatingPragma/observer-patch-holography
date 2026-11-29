"""Recover the DES free time-scaling scan from the published reference-curve dispersions."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import pickletools
import re
import tarfile
from urllib.request import urlopen

import numpy as np
from scipy.optimize import minimize_scalar, brentq

HERE = Path(__file__).resolve().parent
REV = "8ebec41f9a4c82dbccd0eaea700ac4ba91e5baca"
BLOBS = {
    "r": "e77a3661d5a0f557cd69a6ada3a256a407d862f2",
    "i": "d1e464efe610db2bdbb0473eb60da7a6e5ae1ce1",
    "z": "61d4916546afb8d3665de37c462929ee8ee0ea40",
}
SOURCE = f"https://raw.githubusercontent.com/ryanwhite1/DES-Time-Dilation/{REV}/"
LOCAL = HERE / "des-reference-dispersions.npz"
AGING = HERE / "spectral-ages.json"
AGING_TEX_SHA = "1843fbf1a0ac418f5a4474937017b7ec86dc004591c2fe9d8aa9adc44e57525b"


def get_ages():
    with urlopen("https://arxiv.org/src/0804.3595v1", timeout=60) as source:
        archive = source.read()
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
        tex = tar.extractfile("ms.tex").read()
    assert hashlib.sha256(tex).hexdigest() == AGING_TEX_SHA
    table = tex.decode().split(r"\label{table:tdil}", 1)[1].split(r"\enddata", 1)[0]
    records = []
    for name, z, rate, error in re.findall(
        r"(?m)^(\w+)\s*&\s*([\d.]+)\s*&\s*[\d.]+\s*&\s*([\d.]+)\s*\(([\d.]+)\)", table
    ):
        records.append(
            dict(name=name, z=float(z), rate=float(rate), sigma=float(error))
        )
    assert len(records) == 35
    if AGING.exists() and json.loads(AGING.read_text()) != records:
        raise ValueError("Source spectral ages changed")
    if not AGING.exists():
        AGING.write_text(json.dumps(records, indent=2) + "\n")


def age_fit(observations, candidate_b):
    z, rate, err = np.array([(r["z"], r["rate"], r["sigma"]) for r in observations]).T

    def score(b):
        residual = (rate - (1 + z) ** (-b)) / err
        return float(residual @ residual)

    fit = minimize_scalar(
        score, bounds=(-1, 3), method="bounded", options={"xatol": 1e-12}
    )
    assert fit.success
    return dict(
        n=len(z),
        best=float(fit.x),
        profile_68=[
            brentq(lambda b: score(b) - fit.fun - 1, -1, fit.x),
            brentq(lambda b: score(b) - fit.fun - 1, fit.x, 3),
        ],
        best_chi2=float(fit.fun),
        identity_chi2=score(1),
        BAO_spectral_map_chi2=score(candidate_b),
    )


def get_numeric(band):
    with urlopen(SOURCE + "power_dispersion_pickle_" + band, timeout=45) as response:
        raw = response.read()
    assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == BLOBS[band]
    # These pinned files contain one little-endian, C-order, two-dimensional
    # float64 array. Read its numeric bytes directly without executing a pickle.
    ops = [(op.name, arg) for op, arg, _ in pickletools.genops(raw)]
    shape_positions = [
        i
        for i in range(len(ops) - 2)
        if ops[i][0] in ("BININT1", "BININT2")
        and ops[i + 1][0] == "BININT1"
        and ops[i + 2][0] == "TUPLE2"
    ]
    [i] = shape_positions
    n, m = ops[i][1], ops[i + 1][1]
    assert (
        m == 30
        and ("SHORT_BINUNICODE", "f8") in ops
        and ("SHORT_BINUNICODE", "<") in ops
    )
    blocks = [(i, v) for i, (k, v) in enumerate(ops) if k == "BINBYTES"]
    assert len(blocks) == 1 and ops[blocks[0][0] - 1][0] == "NEWFALSE"
    buf = blocks[0][1]
    assert len(buf) == n * m * 8
    a = np.frombuffer(buf, dtype="<f8").reshape(n, m)
    if not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError("Invalid dispersion")
    return a


def refresh():
    with ThreadPoolExecutor(3) as pool:
        arrays = dict(zip(BLOBS, pool.map(get_numeric, BLOBS), strict=True))
    if LOCAL.exists():
        with np.load(LOCAL, allow_pickle=False) as cache:
            for name, data in arrays.items():
                np.testing.assert_array_equal(cache[name], data)
    else:
        np.savez_compressed(LOCAL, **arrays)
    get_ages()


def analyze():
    bs = np.linspace(-1, 2, 30)
    calc = json.loads((HERE / "readouts.json").read_text())
    offsets = [calc["spectral_remap"]["parameters"]["b"], 1.0]
    bands = {}
    with np.load(LOCAL, allow_pickle=False) as data:
        for name in BLOBS:
            a = data[name]
            med = np.array([np.median(col[col > 0]) for col in a.T])
            bands[name] = dict(
                rows=len(a),
                median_dispersion=med.tolist(),
                minimum_grid_exponent=float(bs[np.argmin(med)]),
            )
    pooled = np.mean([b["median_dispersion"] for b in bands.values()], axis=0)
    observations = json.loads(AGING.read_text())
    far = [r for r in observations if r["z"] > 0.2]
    assert len(far) == 13
    return dict(
        source_commit=REV,
        git_blob_ids=BLOBS,
        grid=bs.tolist(),
        per_band=bands,
        mean_of_band_medians=pooled.tolist(),
        minimum_grid_exponent=float(bs[np.argmin(pooled)]),
        target_and_identity=offsets,
        nearest_grid_exponents=[float(bs[np.argmin(abs(bs - x))]) for x in offsets],
        grid_spacing=float(bs[1] - bs[0]),
        spectral_aging=dict(
            source_tex_sha256=AGING_TEX_SHA,
            all=age_fit(observations, offsets[0]),
            high_redshift=age_fit(far, offsets[0]),
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    if opt.upstream:
        refresh()
    out = json.loads(
        json.dumps(analyze()), parse_float=lambda s: float(f"{float(s):.11g}")
    )
    path = HERE / "supernova-reference.json"
    if opt.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != out:
        raise ValueError("Supernova reference dispersion comparison changed")
    print(
        "Verified DES's three-band free exponent scan and its resolution on the proposed clock law."
    )
