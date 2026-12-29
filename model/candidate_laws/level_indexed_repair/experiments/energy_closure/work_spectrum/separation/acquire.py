"""Read a separable-packet work cycle and a free release with a fixed exterior aperture."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.linalg import solve_banded

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
METER = BASE["MOUNT"]
GAIN = BASE["GAIN"]
SUBSTEPS = 16
TIMES = (0, 16, 32, 64)


def apply(diagonal, bond, packet):
    value = diagonal * packet
    value[1:] += bond * packet[:-1]
    value[:-1] += bond * packet[1:]
    return value


def work_words(diagonal, bond, packet):
    # The same two short survival quadratures as the archive of local work.
    out = []
    for dwell in (1 / 8192, 1 / 16384):
        term = packet.copy()
        total = 0.0
        for n in range(1, 15):
            term = (dwell / n) * apply(diagonal, bond, term)
            if n % 2:
                total += float(np.vdot(packet, term).real) * (-1) ** ((n - 1) // 2)
        out.append(round(GAIN * total))
    return out


def population(packet):
    return round(GAIN * float(np.vdot(packet[511:], packet[511:]).real))


def release(diagonal, bond, initial):
    # A repeated unitary Cayley dwell on a fixed real-symmetric generator.
    # Each solve has an inverse of norm at most one. Sum the residual norms.
    a = 1j / (2 * SUBSTEPS)
    lhs = np.zeros((3, len(initial)), complex)
    lhs[0, 1:] = lhs[2, :-1] = a * bond
    lhs[1] = 1 + a * diagonal
    packet = initial.astype(complex)
    output = [population(packet)]
    error = 0.0
    for k in range(1, TIMES[-1] * SUBSTEPS + 1):
        rhs = packet - a * apply(diagonal, bond, packet)
        packet = solve_banded((1, 1), lhs, rhs, check_finite=False)
        residual = packet + a * apply(diagonal, bond, packet) - rhs
        error += np.linalg.norm(residual) + 5e-12
        if k in {t * SUBSTEPS for t in TIMES[1:]}:
            assert abs(1 - np.linalg.norm(packet)) < error < 1e-8
            output.append(population(packet))
    return output


def panels():
    r, p, bond = METER["original_radial"]()
    j = np.arange(1, len(r) + 1)
    start = j * np.maximum(64.0 - j, 0) ** 3
    far = np.maximum(0.0, np.minimum(j - 511.0, 1024.0 - j))
    start /= np.linalg.norm(start)
    far /= np.linalg.norm(far)
    axis = (start - far) / np.sqrt(2)

    def interchange(q):
        return q - 2 * np.vdot(axis, q) * axis

    away = interchange(start)
    back = interchange(away)
    assert np.linalg.norm(back - start) < 1e-13 and np.linalg.norm(away - far) < 1e-13
    bound = p - 1 / r**2
    blank = np.full(len(r), -2 * bond)
    # The free control matches only the measured start energy. Its spatial
    # probabilities and separation readings are subsequently acquired.
    offset = float(start @ ((bound - blank) * start))
    result = {}
    for key, diag in [
        ("A", bound),
        ("B", bound + 0.2 * (j >= 64)),
        ("free", blank + offset),
    ]:
        assert np.max(np.abs(diag)) + 2 * abs(bond) < 1024
        words = []
        for packet in (start, away, back):
            words.extend(work_words(diag, bond, packet))
            words.append(population(packet))
        words.extend(release(diag, bond, start))
        result[key] = words
    return result


def lines():
    # Select the two *previously detected* optical maxima on each mounting.
    # Reproduce their original driven powers before opening the new readings.
    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    old = run_path(str(HERE.parent / "read.py"))
    radius, p, bond = METER["original_radial"]()
    j = np.arange(1, len(p) + 1)
    observed = {}
    for arm, shift in (("A", 0), ("B", 0.2)):
        hd = p + shift * (j >= 64)
        sd = hd - 1 / radius**2
        inv = np.zeros((3, len(sd)))
        inv[0, 1:] = inv[2, :-1] = bond
        inv[1] = sd + 0.72
        source = np.zeros(len(sd))
        source[31] = 1
        for _ in range(125):
            source = solve_banded((1, 1), inv, source, check_finite=False)
            source /= np.linalg.norm(source)
        mean = source @ apply(sd, bond, source)
        illumination = radius * source
        illumination /= np.linalg.norm(illumination)
        record = []
        for freq, count in old["peaks"](archive[f"{arm}/4"]["lines"], "Ada")[:2]:
            width = 1 / 1024
            lhs = np.zeros((3, len(sd)), complex)
            lhs[0, 1:] = lhs[2, :-1] = 1j * bond
            centre = mean + float(freq)
            lhs[1] = width + 1j * (hd - centre)
            rhs = width * illumination
            wave = solve_banded((1, 1), lhs, rhs, check_finite=False)
            res = width * wave + 1j * apply(hd - centre, bond, wave) - rhs
            assert np.linalg.norm(res) / width < 1e-9 * np.linalg.norm(wave)
            power = round(GAIN * np.vdot(wave, wave).real)
            assert power == count
            wave /= np.linalg.norm(wave)
            record.extend(
                [int(freq * 1024), power, *work_words(hd, bond, wave), population(wave)]
            )
        observed[arm] = record
    return observed


def acquire(measurements):
    archive = json.loads((BASE["CHAMBER"] / "books.json").read_text())["arms"]
    initial = {v["level"]: v["books"] for v in archive if v["label"] == "original"}
    return {
        f"{arm}/{lv}": METER["capture"](lv, words, initial[lv])
        for arm, words in measurements.items()
        for lv in (4, 202)
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    for name, measurements in [
        ("books.json.gz", panels()),
        ("line-books.json.gz", lines()),
    ]:
        raw = json.dumps(
            acquire(measurements), sort_keys=True, separators=(",", ":")
        ).encode()
        dest = HERE / name
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(dest.read_bytes())
    print(
        "Reproduced the three work cycles, twelve releases and four optical packets on both mountings."
    )
