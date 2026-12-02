"""Read all terminal material words after equal translation-phase impulses on collider rings."""
import argparse
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from ...receipts import matches
from .spectrum import relative_matrix

HERE = Path(__file__).parent
DIGEST = "a94a6c19141f09abd9019ccdb94c11d65e89ad3c1c0ca976749e24a505d8b8e0"
BOARDS = {"l13": (1719147, 161780), "l202": (4293383343, 4290841757, 4391485517, 4290827250)}
LENGTHS = (18, 24, 30)
PULSES = (-2, -1, 0, 1, 2)
CUTS = (0, 2, 6)
SHOTS = 32768
# Three banks of at most 30 seam frequencies and their sums, two translation quadratures and
# three comparisons for each of four word distributions per preparation.
FAMILY = 180 * (3*(30 + 1) + 2 + 3*4) + 2*3*2*2*2*2
EPS = math.sqrt(math.log(2*FAMILY/0.01) / (2*SHOTS))
GRID = 2.0**-32


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=6)
def bench(n, q):
    """Build the exchange contacts by swapping explicit occupation words."""
    words = sorted(combinations(range(n), q), key=lambda word: sum(1 << x for x in word))
    index = {word: i for i, word in enumerate(words)}
    row, col, values = [], [], []
    for i, word in enumerate(words):
        for a in range(n):
            b = (a+1) % n
            if (a in word) != (b in word):
                target = tuple(sorted(set(word) ^ {a, b}))
                row.extend([i, i])
                col.extend([i, index[target]])
                values.extend([0.5, -0.5])
    h = coo_matrix((values, (row,col)), shape=(len(words), len(words))).tocsr()
    origin = (q-1)/2
    position = np.sin(math.tau*(np.asarray(words)-origin)/n).mean(axis=1)
    adjacent = np.array([q == 2 and (w[-1]-w[0]) in (1,n-1) for w in words])
    return words, index, h, position, adjacent


@lru_cache(maxsize=32)
def distribution(n, q, pulse):
    words, index, h, _, _ = bench(n,q)
    base = n//2 if q == 2 else 0
    source = np.zeros(len(words), complex)
    plane = np.zeros(len(words), complex)
    for j in range(n):
        sites = tuple(sorted((j, (j+1)%n))) if q == 2 else (j,)
        i = index[sites]
        # Two charges receive one phase gradient apiece; the single receives twice the gradient.
        boost = np.exp(1j*math.tau/n * pulse * (2 if q == 1 else 1) * sum(sites))
        plane[i] = np.exp(1j*math.tau*base*j/n)*boost / math.sqrt(n)
        source[i] = plane[i]*(2+2*math.cos(math.tau*j/n)) / math.sqrt(6)
    require(abs(np.vdot(source,source)-1) < 1e-12, "Unnormalized coherent packet")
    probabilities, packet_energies = [], []
    for cut in CUTS:
        ket = source if cut == 0 else expm_multiply((-1j*cut)*h, source)
        probabilities.append(abs(ket)**2)
        if cut in (CUTS[0], CUTS[-1]):
            local = []
            for a in range(n):
                b = (a+1) % n
                swapped = [index[tuple(sorted(set(w) ^ {a,b}))] if (a in w) != (b in w) else i
                           for i, w in enumerate(words)]
                local.append(float(np.linalg.norm(ket-ket[swapped])**2 / 4))
            require(abs(sum(local)-np.vdot(ket,h@ket).real)<1e-11, "Incomplete packet energy")
            packet_energies.append(np.array(local))
    # Twirling the localized packet by all translations erases the three-mode coherences.
    shifts = [[index[tuple(sorted((x+j)%n for x in w))] for w in words] for j in range(n)]
    probabilities.append(probabilities[-1][shifts].mean(axis=0))
    hpsi = h @ plane
    energy = float(np.vdot(plane,hpsi).real)
    variance = float(np.vdot(hpsi,hpsi).real-energy**2)
    return probabilities, energy, variance, packet_energies


def counts(values, size):
    require(len(values) == size and all(type(k) is int and 0 <= k <= SHOTS for k in values),
            "Invalid pointer bank")
    return np.array(values)/SHOTS


def pointer_readout(row):
    n, q, pulse = row["n"], row["q"], row["pulse"]
    laws, energy, _, packet_energies = distribution(n, q, pulse)
    words, _, _, position, adjacent = bench(n, q)
    z = counts(row["translation"], 2)*2 - 1
    allowed = [m for m in range(n) if max(abs(z-np.array([math.cos(m*math.tau/n), -math.sin(m*math.tau/n)]))) <= 2*(EPS+GRID)]
    require(allowed == [((n//2 if q==2 else 0)+2*pulse)%n], "Translation label unresolved")
    seams = counts(row["seams"], n)
    require(np.max(abs(seams-energy/n)) <= EPS+GRID, "Local seam readings reject energy law")
    energy_bound = math.sqrt(n)*EPS + n*GRID
    require(abs(sum(seams)-energy) <= energy_bound, "Complete exchange energy rejected")
    packet_readings = []
    for bank, predicted in zip(row["packetEnergy"], packet_energies, strict=True):
        readings = counts(bank, n)
        require(np.max(abs(readings-predicted)) <= EPS+GRID and
                abs(sum(readings)-sum(predicted)) <= energy_bound, "Packet seam energy rejected")
        packet_readings.append(float(sum(readings)))
    require(len(row["words"]) == len(CUTS), "Missing exposure")
    readings = []
    for observed, law in zip([*row["words"],row["mixture"]], laws, strict=True):
        freq = counts(observed, len(words))
        require(sum(observed) == SHOTS and abs(law.sum()-1)<1e-10, "Incomplete detector words")
        require(np.max(abs(np.cumsum(freq-law))) <= EPS+GRID+1e-12,
                "Ordered joint position distribution rejected")
        y = float(freq @ position)
        require(abs(y-law @ position) <= 2*(EPS+len(words)*GRID), "First spatial harmonic rejected")
        a = float(freq @ adjacent)
        require(abs(a-law @ adjacent) <= EPS+len(words)*GRID, "Adjacency reading rejected")
        readings.append((n/math.tau*y, a))
    return {"readings": readings, "energy": float(seams.sum()), "packet_energy": packet_readings,
            "plane_clicks": sum(row["seams"]), "packet_clicks": [sum(bank) for bank in row["packetEnergy"]],
            "energy_radius": energy_bound,
            "sine_radius": n/math.tau*2*(EPS+len(words)*GRID)}


def work_law(n, pulse):
    """First energy read is sharp on Bernhard's pi preparation. Resolve all final energies."""
    m = (n//2+2*pulse) % n
    values, vectors = np.linalg.eigh(relative_matrix(n,m))
    probabilities = vectors[0,:]**2
    w = values-1
    neg, pos = (w < -1e-10), (w > 1e-10)
    _, mean, variance, _ = distribution(n, 2, pulse)
    require(abs(probabilities.sum()-1) < 1e-12 and abs(probabilities@values-mean) < 1e-12
            and abs(probabilities@(w*w)-variance) < 1e-12, "Word-space work and spectral work differ")
    require(abs(mean-1)<1e-12 and abs(variance-math.sin(math.tau*pulse/n)**2)<1e-12,
            "The adjacent preparation differs from the kick identity")
    return {"lower_energy_probability": round(float(probabilities[neg].sum()), 8),
            "unchanged_energy_probability": round(float(probabilities[~(neg|pos)].sum()), 8),
            "higher_energy_probability": round(float(probabilities[pos].sum()), 8),
            "lower_weighted_work": round(float(probabilities[neg]@w[neg]), 8),
            "higher_weighted_work": round(float(probabilities[pos]@w[pos]), 8),
            "lowest_band_work": round(float(w[0]), 8), "mean_work": 0.0, "work_variance": round(variance, 8)}


def pooled_energy(clicks, banks, n):
    """Invert Poisson-binomial Chernoff tails without a common seam probability."""
    exposures = SHOTS*banks
    require(0 <= clicks <= n*exposures, "Invalid pooled work count")
    threshold = math.log(2*FAMILY/.01)

    def deviance(mean):
        return mean - clicks + clicks*math.log(clicks/mean)

    # Keep the outer endpoint on each side so binary search preserves coverage.
    lo, hi = 0., float(clicks)
    if clicks:
        for _ in range(64):
            mid = (lo+hi)/2
            if deviance(mid) >= threshold:
                lo = mid
            else:
                hi = mid
    lower = max(0.,lo/exposures - n*GRID)
    lo, hi = float(clicks), float(n*exposures)
    if clicks:
        for _ in range(64):
            mid = (lo+hi)/2
            if deviance(mid) >= threshold:
                hi = mid
            else:
                lo = mid
    else:
        hi = min(hi, threshold)
    return lower, min(float(n),hi/exposures + n*GRID)


def pooled_work(results, board, n, q, pulse):
    """Compare final ± pulse copies to launch blanks on one board, counting each blank once."""
    blanks = [results[board,f,n,0,q] for f in BOARDS[board]]
    kicked = [results[board,f,n,s,q] for f in BOARDS[board] for s in (-pulse,pulse)]
    output = {}
    for instrument in ("plane", "packet"):
        def clicks(row, cut):
            return row["plane_clicks"] if instrument == "plane" else row["packet_clicks"][cut]
        before = pooled_energy(sum(clicks(row,0) for row in blanks),len(blanks),n)
        after = pooled_energy(sum(clicks(row,-1) for row in kicked),len(kicked),n)
        bounds = after[0]-before[1], after[1]-before[0]
        output[instrument] = [math.floor(bounds[0]*1e6)/1e6,math.ceil(bounds[1]*1e6)/1e6]
    return output


def read(data):
    require(data["version"] == 1 and data["shots"] == SHOTS and data["cuts"] == list(CUTS)
            and data["pulses"] == list(PULSES), "Unknown campaign")
    results = {}
    for trial in data["trials"]:
        key = tuple(trial[k] for k in ("board", "fixture", "n", "pulse", "q"))
        board, fixture, n, pulse, q = key
        require(fixture in BOARDS.get(board, ()) and n in LENGTHS and pulse in PULSES
                and q in (1,2) and key not in results, "Unexpected or repeated preparation")
        results[key] = pointer_readout(trial)
    require(len(results) == 180, "Incomplete experiment")
    panels = {}
    for n in LENGTHS:
        for q in (1, 2):
            for amplitude in (1, 2):
                progress = {str(c): [] for c in CUTS}
                mixture, surviving, calibrated_work, packet_work = [], [], [], []
                for board, fixtures in BOARDS.items():
                    for fixture in fixtures:
                        def arm(pulse):
                            return results[board, fixture, n, pulse, q]
                        left, right, blank = arm(-amplitude), arm(amplitude), arm(0)
                        radius = right["sine_radius"]
                        for t, c in enumerate(CUTS):
                            # Odd-in-impulse displacement; positive is forward for a single.
                            y = (right["readings"][t][0] - left["readings"][t][0])/2
                            progress[str(c)].append(y)
                        mix = (right["readings"][-1][0] - left["readings"][-1][0])/2
                        mixture.append(mix)
                        for kicked in (left,right):
                            if q == 2:
                                surviving.append(kicked["readings"][2][1])
                            calibrated_work.append(kicked["energy"]-blank["energy"])
                            # The blank at launch equals the unpulsed packet. Compare to the
                            # kicked packet's final energy on matched copies of its flight.
                            packet_work.append(kicked["packet_energy"][-1]-blank["packet_energy"][0])
                def extrema(seq):
                    return [round(min(seq),6), round(max(seq),6)]
                sign = 1 if q==1 else -1
                panels[f"{n}/{q}/{amplitude}"] = {
                    "six_fixture_odd_spatial_readings": {key:extrema(v) for key,v in progress.items()},
                    "final_resolved_in_predicted_direction": sum(sign*y>radius for y in progress["6"]),
                    "spatial_interval_halfwidth_upper": math.ceil(radius*1e6)/1e6,
                    "dephased_final_readings": extrema(mixture),
                    "dephased_resolved": sum(abs(y)>radius for y in mixture),
                    "final_adjacent_fraction": extrema(surviving) if surviving else None,
                    "twelve_plane_work_contrasts": extrema(calibrated_work),
                    "twelve_packet_work_contrasts": extrema(packet_work),
                    "work_interval_halfwidth_upper": math.ceil(2*right["energy_radius"]*1e6)/1e6,
                    "pooled_work_intervals": {board: pooled_work(results,board,n,q,amplitude) for board in BOARDS},
                }
    return {"preparations": len(results), "shots_per_bank": SHOTS, "exposure_cuts": list(CUTS),
            "confidence_family_cap": FAMILY, "tail_budget": .01, "by_length_charge_abs_pulse": panels,
            "two_measurement_pair_work": {f"{n}/{p}":work_law(n,p) for n in LENGTHS for p in (0,1,2)}}


def result():
    raw = gzip.decompress((HERE/"release-counts.json.gz").read_bytes())
    require(sha256(raw).hexdigest()==DIGEST, "Release count digest differs")
    return read(json.loads(raw))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    measured = result()
    if args.verify:
        require(matches(HERE/"release.json",measured), "Release receipt differs")
        print("Verified 180 preparations with all terminal charge outcomes")
    else:
        print(json.dumps(measured,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
