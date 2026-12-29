"""Read the receiver calibration and the independent in-flight work controls."""

from fractions import Fraction as F
from math import ceil
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[3]
STEP = PHOTON / "phase_pairs/chamber/loading/step"
CHAMBER = runpy.run_path(str(STEP / "check_step.py"))
FLIGHT = runpy.run_path(str(PHOTON / "flight_field_energy/read.py"))


def overlap(axes):
    # Mean of (observed X+iY) times the conjugated input unit direction.
    real = sum(x * sx + y * sy for sx, sy, x, y in axes)
    imag = sum(y * sx - x * sy for sx, sy, x, y in axes)
    return real / 4, imag / 4


def direct_loads():
    read_archive, read_words = CHAMBER["read_archive"], CHAMBER["read_words"]
    gain, dwell, flow_dwell = (CHAMBER[k] for k in ("G", "T", "TAU"))
    work = read_archive(STEP / "books.json.gz")
    flow = read_archive(STEP / "current.json.gz")
    work_axes, flow_axes = [], []
    standards = {
        "real-plus": (1, 0), "real-minus": (-1, 0),
        "imag-plus": (0, 1), "imag-minus": (0, -1),
    }
    for name, (sx, sy) in standards.items():
        words = read_words(work[name], 230854, (25405, 51546), 12)
        energy = [F(8 * words[i + 1] - words[i], 3 * gain * dwell)
                  for i in range(0, 8, 2)]
        x, y = (energy[3] - energy[2]) / 256, (energy[0] - energy[1]) / 256
        a, b, c, d = read_words(flow[name], 98374, (10621, 22170), 4)
        y_flow = F(8 * (c - d) - (a - b), 6 * gain * flow_dwell * 128)
        work_axes.append((sx, sy, x, y))
        flow_axes.append((sx, sy, x, y_flow))
    work_error = CHAMBER["WORK_ERROR"] / 256
    flow_error = CHAMBER["CURRENT_ERROR"] / 128
    for description, axes, error in (
        ("signed work", work_axes, work_error),
        ("signed work X, unmasked flow Y", flow_axes, (work_error + flow_error) / 2),
    ):
        re, im = overlap(axes)
        assert abs(re - 1) <= error and abs(im) <= error
        assert re - error > F(99997, 100000)
        upper_error = ceil(error * 10**9) / 10**9
        print(f"{description}: K=({float(re):.9f}, {float(im):.9f}), "
              f"component error <= {upper_error:.9f}")
    # Direction of an unknown phase is allowed. A projective X measurement
    # followed by X repreparation attains the classical bound on this quartet.
    axes = list(standards.values())
    assert overlap([(x, y, F(x), F(0)) for x, y in axes]) == (F(1, 2), 0)
    assert overlap([(x, y, F(-y), F(x)) for x, y in axes]) == (0, 1)
    assert overlap([(x, y, F(1), F(0)) for x, y in axes]) == (0, 0)


def pre_capture():
    load, tickets, delta, face = (FLIGHT[k] for k in ("load", "tickets", "delta", "field"))
    archive = load(PHOTON / "flight_field_energy/books.json.gz")
    rows, roster = archive["rows"], archive["roster"]
    settings = sorted({tuple(key.split("/")[:2]) for key in rows})
    assert len(rows) == 21 and len(settings) == 7
    tails = []
    shifts = {}
    for sense, setting in settings:
        face_pair = {}
        for source in ("flight", "local", "dark"):
            row = rows[f"{sense}/{setting}/{source}"]
            cut = row["cut"]
            prefix = cut["history"]
            before = tickets(prefix, roster)
            face_pair[source] = tuple(face(f, cut, roster) for f in archive["faces"])
            attempts = row["prices"]["2011"]
            assert attempts[:-1] == ([[False, {}]] if source == "dark" else [])
            success, proof = attempts[-1]
            assert success and tickets(proof, roster) == {(2011, 2004): 1}
            if source == "dark":
                assert before.total() == 0 and row["capture"] == {}
                continue
            assert before[1994, 2011] == 1 and prefix["2011"] == "03"
            assert sorted(roster["2011"])[0] == 1994
            assert "160" not in prefix
            if source == "flight":
                assert before[1940, 2035] == 1
                assert before.total() == {"1": 5, "-1": 7}[sense]
            else:
                assert before == {(1994, 2011): 1}
            tail = delta(prefix, row["capture"])
            after = tickets(tail, roster)
            assert after[2011, 2004] == after[417, 160] == 1
            tails.append(tail)
        assert face_pair["local"] == face_pair["dark"]
        shift = tuple(a - b for a, b in zip(face_pair["flight"], face_pair["local"], strict=True))
        assert shift == {"1": (-2, 2), "-1": (4, 1)}[sense]
        shifts[sense] = shift
    assert len(tails) == 14 and all(tail == tails[0] for tail in tails)
    print(f"2011: seven flight/substitute/dark panels. Both funded arms receive word 03; "
          f"all 14 continuations coincide. Paired face changes {shifts}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    pre_capture()
    direct_loads()
