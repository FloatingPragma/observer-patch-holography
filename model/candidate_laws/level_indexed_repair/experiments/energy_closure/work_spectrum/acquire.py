"""Send local work data and an independent dipole-frequency scan through paid contacts."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import zlib

import numpy as np
from scipy.linalg import solve_banded

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
CHAMBER = LAW / "openwave/chamber"
MOUNT = run_path(str(CHAMBER / "line_weights/pulsed/acquire.py"))
GAIN = 2**23 - 1
DWELL = 1 / 8192
GRID = range(205, 820)


def local_work(d, b, sign):
    # Fourteen local Taylor actions include every term through degree 14.
    # Padded rows represent the complete finite operator on each input's cone.
    n = len(d) - int(sign != 0)
    starts = np.arange(n)[:, None]
    offsets = np.arange(-14, 16)
    local = starts + offsets
    valid = (local >= 0) & (local < len(d))
    diagonal = np.where(valid, d[np.clip(local, 0, len(d) - 1)], 0)
    right = np.where(
        valid[:, :-1] & valid[:, 1:], b[np.clip(local[:, :-1], 0, len(b) - 1)], 0
    )
    first = np.zeros_like(diagonal)
    first[:, 14] = 1
    if sign:
        first[:, 15] = sign
    term = first.copy()
    reading = np.zeros((n, 2))
    for degree in range(1, 15):
        product = diagonal * term
        product[:, 1:] += right * term[:, :-1]
        product[:, :-1] += right * term[:, 1:]
        term = product * (DWELL / degree)
        if degree % 2:
            value = term[:, 14].copy()
            if sign:
                value = (value + sign * term[:, 15]) / 2
            value *= (-1) ** ((degree - 1) // 2)
            reading[:, 0] += value
            reading[:, 1] += value / 2**degree
    return np.rint(reading * GAIN).astype("<i4")


def static_codes(diagonals, links):
    fields = [
        local_work(d, b, sign)
        for d, b in zip(diagonals, links, strict=True)
        for sign in (0, 1, -1)
    ]
    joined = np.concatenate(fields)
    delta = np.diff(joined, axis=0, prepend=np.zeros((1, 2), dtype="<i4")).astype("<i4")
    return delta.tobytes()


def spectrum(diagonals, links, radius):
    low, excited = diagonals
    hop, p_hop = links
    cooling = np.zeros((3, len(low)))
    cooling[0, 1:] = cooling[2, :-1] = hop
    cooling[1] = low + 0.72
    source = np.zeros(len(low))
    source[31] = 1
    for _ in range(125):
        source = solve_banded((1, 1), cooling, source)
        source /= np.linalg.norm(source)
    action = low * source
    action[1:] += hop * source[:-1]
    action[:-1] += hop * source[1:]
    reference = float(np.dot(source, action))
    residual = np.linalg.norm(action - reference * source)
    assert residual < 1e-10
    # A separate spatial work comparator projects Hs onto, then away from,
    # the normalized prepared input. Repeat the residual channel on a single
    # bin, where its two neighbouring components are large.
    residual_gain = 2**28
    work_word = round(2**22 * reference)
    err_word = min(GAIN, round(residual_gain * float(residual)))
    control = min(GAIN, round(residual_gain * float(np.hypot(hop[30], hop[31]))))
    calibration = np.array([work_word, err_word, control], dtype="<i4").tobytes()
    dipole = radius * source
    dipole /= np.linalg.norm(dipole)
    width = 1 / 1024
    matrix = np.zeros((3, len(low)), dtype=complex)
    matrix[0, 1:] = matrix[2, :-1] = 1j * p_hop
    values = []
    for tick in GRID:
        matrix[1] = width + 1j * (excited - reference - tick / 1024)
        field = solve_banded((1, 1), matrix, width * dipole, check_finite=False)
        values.append(round(GAIN * float(np.vdot(field, field).real)))
    matrix[1] = width + 1j * (excited - reference - 0.5)
    no_drive = solve_banded((1, 1), matrix, np.zeros_like(dipole))
    assert np.count_nonzero(no_drive) == 0
    return calibration, np.array([*values, 0], dtype="<i4").tobytes()


def deliver(raw, level, commission):
    compressed = zlib.compress(raw, 9)
    padded = compressed + bytes((-len(compressed)) % 3)
    data = [
        len(compressed),
        *(
            int.from_bytes(padded[i : i + 3], "big", signed=True)
            for i in range(0, len(padded), 3)
        ),
    ]
    return [
        MOUNT["capture"](level, data[i : i + 48], commission)
        for i in range(0, len(data), 48)
    ]


def acquire():
    radius, p, off = MOUNT["original_radial"]()
    s = p - 1 / radius**2
    links = [np.full(len(p) - 1, off) for _ in (s, p)]
    previous = json.loads((CHAMBER / "books.json").read_bytes())["arms"]
    commissioning = {
        row["level"]: row["books"] for row in previous if row["label"] == "original"
    }
    panels = {}
    for arm, offset in (("A", 0.0), ("B", 0.2)):
        addition = offset * (np.arange(1, len(p) + 1) >= 64)
        diagonals = (s + addition, p + addition)
        static = static_codes(diagonals, links)
        commission, optics = spectrum(diagonals, links, radius)
        for level in (4, 202):
            panels[f"{arm}/{level}"] = {
                "work": deliver(static, level, commissioning[level]),
                "lines": deliver(optics, level, commissioning[level]),
                "cooler": deliver(commission, level, commissioning[level]),
            }
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Both local surveys and dipole scans reproduce on complete Level 4 and bounded Level 202."
    )
