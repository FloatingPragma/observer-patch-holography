"""Acquire the ordinary clocks, native releases and remote tag on the same construction."""

import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.executable_model import federation
from ..acquire import publications, binomial, ordinary, store_or_check
from ...measure import draw
from . import contacts, motion

HERE = Path(__file__).resolve().parent
N = 2**44
CLOCK = 2**54
SCOUT = 2**18
SEED = 192932935


def counts(rng, n, p):
    p = np.maximum(0, np.asarray(p))
    assert abs(p.sum() - 1) < 4e-10
    return draw(rng, n, p / p.sum())


def histogram(rng, p):
    a = counts(rng, N, p)
    return {str(i): int(n) for i, n in enumerate(a) if n}


def probe_terms(car, ports):
    terms = sorted({tuple(sorted((u, v))) for u in ports for v in car.neighbours[u]})
    return terms + [(u, -1) for u in ports for _ in range(6 - car.degree[u])]


def cost_read(car, terms, occupied, closed, k, spectral):
    p = np.zeros(64)
    for a, b in terms:
        u = occupied.get(a, 0)
        if b < 0:
            p[k * u * u] += 1
        else:
            p += spectral[int((a, b) in closed), u, occupied.get(b, 0)]
    return p / len(terms)


def standards(car, k, q, sites, x, y, z, rng):
    spectra, sym, click = contacts.instruments(k)
    contacts.uniform_launch(car, q, k)
    private = int(np.sum(6 - car.degree))
    M = len(car.seams) + private
    # Uniform-mode reduced ordinary pair is vacuum or the symmetric q wave.
    cat = np.zeros(64)
    cat[0] = 1
    bond = (1 - 2 / car.n) * cat + 2 / car.n * sym[q]
    priv = (1 - 1 / car.n) * cat.copy()
    priv[k * q * q] += 1 / car.n
    rest = histogram(rng, (len(car.seams) * bond + private * priv) / M)
    cols = [ordinary.law.SRC.index(v) for v in ((q, 0), (0, q))]
    half = expm(-0.5j * np.pi * ordinary.law.seam_term(k))[cols[1], cols[0]]
    kinetic = int(binomial(rng, N, abs(half) ** 2))
    t = probe_terms(car, [x, y])
    zterms = probe_terms(car, [z])
    shutters = {}
    for mask in motion.MASKS:
        closed, es = motion.open_edges(car, sites, mask)
        bits = np.array([int(e in closed) for e in car.seams])
        read = binomial(rng, SCOUT, np.array(click[q])[bits])
        measured = [
            edge for edge, j in zip(car.seams, read, strict=True) if j > SCOUT / 2
        ]
        assert measured == es
        shutters[str(2 * mask[0] + mask[1])] = dict(
            links=len(read),
            shut=[
                list(e) for e, j in zip(car.seams, read, strict=True) if j <= SCOUT / 2
            ],
            minimum_margin=int(min(abs(read - SCOUT // 2))),
        )
    calibrations = {}
    for name, mask, extra in [
        *((str(2 * i + j), (i, j), False) for i, j in motion.MASKS),
        ("mobile", (0, 1), True),
    ]:
        closed, _ = motion.open_edges(car, sites, mask)
        occup = {z: 2} if extra else {}
        calibrations[name] = [
            histogram(rng, cost_read(car, t, occup | {p: q}, closed, k, spectra))
            for p in (x, y)
        ]
    return dict(
        rest_terms=M,
        rest=rest,
        kinetic_half_crossings=kinetic,
        phase_terms=len(t),
        phase=calibrations,
        source_terms=len(zterms),
        mobile_source_energy=histogram(
            rng, cost_read(car, zterms, {z: 2}, set(), k, spectra)
        ),
        parked_write_energy=histogram(rng, spectra[1, 0, 0]),
        exchange_graphs=shutters,
    )


def clocks(times, rng):
    h = ordinary.law.seam_term(8)[np.ix_([1, 3], [1, 3])]
    frames = []
    for t in times:
        v = expm(-1j * t * h)[:, 0]
        z, y = 2 * abs(v[0]) ** 2 - 1, 2 * (v[0].conj() * v[1]).imag
        frames.append([int(binomial(rng, CLOCK, (1 + x) / 2)) for x in (z, y)])
    return frames


def allocations(rng, pulse, arm):
    if arm in ("sparse", "dense"):
        raw = publications(rng, pulse, arm, N)
        return raw, np.sum(raw, axis=0).tolist() + [0]
    idx = 4 if arm == "mobile" else int(arm)
    return [], [N * int(i == idx) for i in range(5)]


def phase_banks(rng, pulse, curves):
    banks = {}
    for arm in ("0", "1", "2", "3", "mobile", "sparse", "dense"):
        slices = []
        for j in range(len(motion.TIMES)):
            runs = []
            for phase in (0, 1):
                for pointer in (0, 1):  # fresh cohort for each noncommuting receiver
                    raw, mix = allocations(rng, pulse, arm)
                    tags = np.zeros((2, 3), dtype=np.int64)
                    for i, n in enumerate(mix):
                        if n:
                            tags[i % 2 if i < 4 else 1] += counts(
                                rng, n, curves[i][j, pointer, phase]
                            )
                    assert tags.sum() == N
                    runs.append(
                        dict(
                            right_and_terminal=tags.tolist(),
                            publication_counts=list(map(int, mix)) if raw else [],
                        )
                    )
            slices.append(runs)
        banks[arm] = slices
    return banks


def distant_banks(rng, pulse, car, k, q, sites, x, y, far):
    curves = [motion.remote(car, sites, mask, q, k, x, y, far) for mask in motion.MASKS]
    out = {}
    for arm in ("0", "1", "2", "3", "sparse", "dense"):
        frames = []
        for j in range(len(motion.FREE)):
            _, mix = allocations(rng, pulse, arm)
            tagged = np.zeros((2, 2), dtype=np.int64)
            for i, n in enumerate(mix[:4]):
                if n:
                    passed = binomial(rng, n, curves[i][j])
                    tagged[i % 2] += [n - passed, passed]
            assert tagged.sum() == N
            frames.append(tagged.tolist())
        out[arm] = frames
    return out


def run():
    rng = np.random.default_rng(SEED)
    pulse, _ = ordinary.transport.source.native_apparatus()
    probe = contacts.integer_columns()
    out = dict(
        seed=SEED,
        starts=N,
        clock_starts=CLOCK,
        scout_starts=SCOUT,
        native_marked_columns=probe,
        times=list(motion.TIMES),
        midpoints=list(motion.MID_TIMES),
        short=motion.SHORT,
        end=motion.END,
        free=list(motion.FREE),
        clocks=clocks(motion.TIMES, rng),
        standard_clocks=clocks((np.pi / 2, np.pi), rng),
        distant_clocks=clocks(motion.FREE, rng),
        publications={
            arm: publications(rng, pulse, arm, N) for arm in ("sparse", "dense")
        },
        deposition={},
        boards={},
    )
    for q in (1, 2):
        _, _, response = contacts.instruments(8)
        prob = response[q]
        out["deposition"][str(q)] = {}
        for arm in ("dense", "sparse"):
            raw = publications(rng, pulse, arm, N)
            joint = []
            for n, (i, j) in zip(np.sum(raw, axis=0), motion.MASKS, strict=True):
                # No crossing is the ordinary recorded indicator for a written link.
                law = np.kron([prob[i], 1 - prob[i]], [prob[j], 1 - prob[j]])
                joint.append(counts(rng, n, law).tolist())
            out["deposition"][str(q)][arm] = dict(by_delay=raw, source_and_reads=joint)
    for level, k in ((0, 8), (1, 8), (0, 7)):
        car = federation(level)
        sites, x, y, z, far = motion.addresses(car)
        readers = {}
        for q in (1, 2):
            cal = standards(car, k, q, sites, x, y, z, rng)
            curves = [
                motion.release(car, sites, mask, q, k, x, y, None)
                for mask in motion.MASKS
            ]
            curves.append(motion.release(car, sites, (0, 1), q, k, x, y, z))
            readers[str(q)] = dict(
                standards=cal,
                phase=phase_banks(rng, pulse, curves),
                distant=distant_banks(rng, pulse, car, k, q, sites, x, y, far),
            )
        out["boards"][f"{car.cells}_{k}"] = dict(
            ports=car.n,
            seams=len(car.seams),
            sites=[list(e) for e in sites],
            arm=[x, y],
            mobile=z,
            far=far,
            degrees=[int(car.degree[i]) for i in (x, y, z)],
            readers=readers,
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    store_or_check(HERE / "records.json", run(), args.write)
    print(
        "Verified native double writes, ordinary phase and population records, both tags and free mobile calibrations."
    )
