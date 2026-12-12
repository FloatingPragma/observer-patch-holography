"""Plateau and translated exchange windows on the Level 4 birth."""

from hashlib import sha256
from pathlib import Path
import argparse
import json

import numpy as np

from ....electric import repair_terms, swap_term
from ..two_cut import acquire as base

HERE = Path(__file__).parent
WIDTH, GUARD, UNIT = 256, 2, 10**12
TICKS = WIDTH + 2 * GUARD
RATES = ["0", "1/128", "1/64", "1/36", "1/32", "1/24", "1/16"]
PROBES = [[], *[[k] for k in range(WIDTH)], [0, 1], [0, 128]]


def clicks(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def setup(mounted):
    links = base.certify(mounted)
    _, bridges, _ = base.graph(4)
    for x, y in [(480, 483), (481, 483), (290, 481), (290, 291), (483, 482)]:
        assert bridges.has_edge(x, y)
    ledger, seed, gates = base.hardware()
    # Transpose 482 and 481 across 483 after the authenticated loader.
    # No other chart readings are changed by this transposition.
    initial = np.zeros(5)
    for j in np.flatnonzero(seed):
        word = list(ledger[j]["word"])
        flux = ledger[j]["F"].copy()
        for i in (1, 0, 1):
            step = swap_term(word[i], word[i + 1], flux[i])
            word[i], word[i + 1], flux[i] = step.left, step.right, step.flux
        location = base.WORDS.index(tuple(word))
        assert flux == ledger[location]["F"]
        initial[location] = seed[j]
    assert np.allclose(initial, gates[0][:, 3], rtol=0, atol=1e-14)

    S = np.zeros((2, 2))
    for i in (0, 1):
        left, centre, _ = ledger[i]["word"]
        before = ledger[i]["F"][0]
        (idle,) = repair_terms(left, centre, before)
        assert (idle.left, idle.right, idle.flux, idle.amplitude) == (
            left,
            centre,
            before,
            1,
        )
        z = swap_term(left, centre, before)
        assert (z.left, z.right, 4) == ledger[1 - i]["word"] and z.flux == ledger[
            1 - i
        ]["F"][0]
        S[1 - i, i] = float(z.amplitude)
    # Calculate both dwell factors from actual held visitor fields.
    D = np.empty((2, 2), complex)
    for i in (0, 1):
        for j, F in enumerate((ledger[i]["F"], ledger[i]["shifted"][0])):
            D[j, i] = np.exp(-1j * sum(x * x for x in F) / 108)
    work = np.array([item["prices"][0] for item in ledger])
    return links, ledger, (initial[:2], S, D, gates[0], work)


def run_bank(instrument, n, visits, events):
    """A row for each visit pattern. Read raw prices before and after a terminal echo."""
    initial, S, D, J, W = instrument
    pulses = np.zeros((n, len(visits)), dtype=int)
    for col, ages in enumerate(visits):
        for k in ages:
            assert 0 <= k < WIDTH
            pulses[n - GUARD - 1 - k, col] = 1
    # Two sharp calibration inputs, followed by the coherent one.
    copies = np.vstack([np.eye(2), initial])
    states = np.tile(copies.astype(complex), (len(visits), 1, 1))
    sharp = []
    for tick in range(n):
        if tick in events:
            states = states @ S.T
        sharp.append(np.round(abs(states[0, :2, 0]) ** 2).astype(int).tolist())
        p = abs(states) ** 2
        assert np.max(abs(p[:, 2, :] - 0.5)) < 1e-12
        assert (
            np.max(abs(p[:, 0:2] - np.array([[a, 1 - a] for a in sharp[-1]]))) < 1e-12
        )
        states *= D[pulses[tick], None, :]
    # The location mark is permanent. The marked probabilities are an equal
    # mixture of the sharp calibration copies, with every outcome included.
    padded = np.pad(states, ((0, 0), (0, 0), (0, 3)))
    prices = [abs(padded) ** 2 @ W]
    for phase in (1, 1j):
        marked = padded.copy()
        marked[:, :, 0] *= phase
        prob = abs(marked @ J.T) ** 2
        assert np.max(abs(prob.sum(axis=2) - 1)) < 1e-12
        prices.append(prob @ W)
    bank = np.stack(prices, axis=-1)
    return sharp, clicks(bank[:, 2]), clicks(bank[:, :2].mean(axis=1))


def study(mounted):
    links, ledger, apparatus = setup(mounted)
    calibration = []
    for n in [0, 1, 13, 31, 61, 127]:
        _, data, _ = run_bank(apparatus, n, [[]], [])
        calibration.append([n, data[0]])
    cases = []
    for r in (None, 0, 32, 64, 128):
        events = [] if r is None else [GUARD + WIDTH // 2 - r, GUARD + WIDTH - r]
        sharp, bank, mark = run_bank(apparatus, TICKS, PROBES, events)
        # Lossless dictionary compression of the rounded records.
        table = []
        addresses = []
        for pair in zip(bank, mark):
            if pair not in table:
                table.append(pair)
            addresses.append(table.index(pair))
        cases.append(
            dict(
                after=r,
                exchanges=events,
                first_left="".join(str(a) for a, b in sharp),
                first_centre="".join(str(b) for a, b in sharp),
                prices=table,
                records=addresses,
            )
        )
    return dict(
        manifest_sha256=base.MANIFEST,
        sphere=base.DIGEST,
        hardware_sha256=sha256(Path(base.__file__).read_bytes()).hexdigest(),
        design=base.digest(HERE / "DESIGN.md"),
        links=links,
        circuit=[
            {k: item[k] for k in ("word", "F", "shifted", "prices")} for item in ledger
        ],
        owners=[481, 483],
        writer=480,
        reader=291,
        visitor_seat=290,
        unit=UNIT,
        wait=TICKS,
        guard=GUARD,
        rates=RATES,
        ages=PROBES,
        frames=["direct", "echo", "quarter_echo"],
        calibration=calibration,
        cases=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--local",
        action="store_true",
        help="Verify local chart without mounted manifest",
    )
    print(json.dumps(study(not cli.parse_args().local), separators=(",", ":")))
