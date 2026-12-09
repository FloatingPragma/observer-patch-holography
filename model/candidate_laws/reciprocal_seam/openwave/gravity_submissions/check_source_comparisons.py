"""Independent numerical reconstruction of the chamber entropy and distant scattered flux."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import bisect

BASE = Path(__file__).resolve().parent.parent
MASS = BASE / "row_26/tagged_mass_response"
CLOCK = BASE / "row_27/tagged_clock_survey"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def read(path):
    return json.loads(path.read_bytes())


def chamber():
    source = read(MASS / "released_source/source.json")
    assert source["manifest_sha256"] == PIN
    rows = source["rows"]
    owners = [52, 40, 55, 20, 228, 43]
    edges = [(0,1), (0,2), (0,3), (1,4), (1,5)]
    for i,j in edges:
        row = rows[str(owners[i])]
        assert row["ports"][row["neighbours"].index(owners[j])] >> 4 != 3
    words = [(0,-3,1,1,1,1)]  # charge in thirds suffices for this fixed one-colour completion
    permutations = [[] for _ in edges]
    for word in words:
        for (a,b), permutation in zip(edges, permutations):
            new = list(word)
            new[a],new[b] = new[b],new[a]
            partner = tuple(new)
            if partner not in words:
                words.append(partner)
            permutation.append(words.index(partner))
    # Sum outward transfers on each of the two components separated by its tree edge.
    fields = np.array([[1+w[0]+w[2]+w[3], *(1-q for q in w[2:])] for w in words])
    assert len(words) == 30
    h18 = np.diag((fields**2).sum(axis=1))
    for perm in permutations:
        h18 += 9*(np.eye(len(words),dtype=int)-np.eye(len(words),dtype=int)[perm])
    levels, frame = eigh(h18/18, driver="evd")
    assert np.all(np.diff(levels)>0)
    return owners, edges, words, fields, permutations, h18, levels, frame


def signed_populations(frame):
    data = read(MASS / "strain_identification/result.json")
    result = np.zeros((2,len(frame)))
    for item in data["signed_selector"]:
        setting, quota = item["setting"], F(item["quota"])
        if isinstance(setting, int):
            vector = frame[setting]
        else:
            _,i,j,sign = setting
            vector = (frame[i]+sign*frame[j])/sqrt(2)
        result[int(quota<0)] += float(abs(quota))*vector**2
    assert max(abs(result.sum(axis=1)-1)) < 2e-14
    return result


def optical(owners, edges, fields):
    aperture = read(CLOCK / "source.json")
    assert aperture["manifest_sha256"] == PIN
    seams = [(a,b) for a,b,_ in aperture["electric"]]
    C = np.zeros((len(seams),len(aperture["faces"])),dtype=int)
    def edge(a,b):
        return seams.index(tuple(sorted((a,b)))), (1 if a<b else -1)
    for j,face in enumerate(aperture["faces"]):
        for a,b in pairwise(face+face[:1]):
            k, sign = edge(a,b)
            C[k,j] = sign
    A = C@C.T
    n = len(A)
    ident = np.eye(n,dtype=int)
    # With initial magnetic field zero, solve the second-order electric recurrence
    # in integer numerators at appointments 0, 1, 2 and 3.
    propagators = [ident, 9*ident-A]
    for _ in range(2):
        propagators.append((18*ident-A)@propagators[-1] - 81*propagators[-2])
    initial = np.tile(np.array([v for _,_,v in aperture["electric"]])[:,None], (1,len(fields)))
    for (i,j), flux in zip(edges, fields.T):
        row, sign = edge(owners[i],owners[j])
        initial[row] = sign*flux
    contact, c = edge(203,200)
    launch, a = edge(248,251)
    far, r = edge(202,249)
    f = c*(propagators[2]@initial)[contact]
    tag = [-F(int(c*a*propagators[k][contact,launch]),9**k) for k in (0,1,2)]
    assert tag == [0,F(1,9),F(7,27)]
    gain = F(int(4*r*c*propagators[1][far,contact]),9)
    assert gain == F(4,9)
    return f, tag, gain


def entropy_check(levels, frame, fields, contact_numerators):
    doc = read(BASE / "gravity_submissions/region_entropy/result.json")
    plus, minus = signed_populations(frame)
    difference = plus-minus
    entropy = lambda p: -p@np.log(p)
    slope = lambda t: -difference@np.log(minus+t*difference)
    peak = bisect(slope,0,1,xtol=1e-14)
    partner = bisect(lambda t: entropy(minus+t*difference)-entropy(minus),peak,1,xtol=1e-14)
    gap = partner * (levels@difference)
    js = entropy((plus+minus)/2)-(entropy(plus)+entropy(minus))/2
    for key, val in [("maximizing_plus_weight",peak),("second_equal_entropy_plus_weight",partner),
                     ("energy_gap_at_equal_entropy_contact_units",gap),("half_mixture_information_nats",js)]:
        low, high = doc[key]
        assert low <= val <= high
    panel = doc["mixed_source_receiver"]
    mapping = {}
    for n, field in zip(contact_numerators, fields):
        assert mapping.setdefault(F(int(n),81), int(field[0])**2) == int(field[0])**2
    scores = [mapping[x] for x in map(F,panel["bins"])]
    weighted = sum((x-y)*s for (x,y),s in zip(zip(*panel["mixed_and_minus_counts"]),scores))
    measured = F(weighted, 18*panel["draws_per_arm"])
    assert panel["measured"][0] <= float(measured) <= panel["measured"][1]
    tolerance = 2*(sqrt(30)*1e-8+15/2**32)
    radius = (max(scores)-min(scores))/18*(sqrt(log(200)/panel["draws_per_arm"])+tolerance)
    assert abs(panel["interval_99"][0] - (float(measured)-radius)) < 4e-9
    assert abs(panel["interval_99"][1] - (float(measured)+radius)) < 4e-9
    print(f"Entropy maximum {peak:.10f}, equal point {partner:.10f}, gap {gap:.10f}, "
          f"mixture information {js:.10f}, counted energy {float(measured):.10f}.")


def holder_check(owners, edges, words, h18, levels, frame):
    receipt = read(MASS / "strain_identification/holder-history.json")
    assert receipt["manifest_sha256"] == PIN and receipt["holders"] == owners[2:]
    high, low = signed_populations(frame)
    delta = (frame * (high - low)) @ frame.T
    energy = float(levels @ (high - low))
    h = h18 / 18
    evolution = (frame * np.exp(-1j * levels)) @ frame.T
    parity = live = after_first = 0.
    for centre, leaf in edges[1:]:
        unequal = np.array([word[centre] != word[leaf] for word in words])
        parity += delta.diagonal() @ unequal / 8
        q = np.array([word[leaf] for word in words])
        separated = delta * (q[:, None] == q)
        after_first += np.trace(h @ separated) / 4
        for stock in set(q):
            cols = np.where(q == stock)[0]
            rows = np.where(q != stock)[0]
            cross = evolution[np.ix_(rows, cols)]
            live += np.trace(cross @ delta[np.ix_(cols, cols)] @ cross.conj().T).real / 4
    assert abs(parity + 9 * energy / 16) < 1e-13
    assert abs(after_first - 7 * energy / 16) < 1e-13
    for label, predicted in (("parity", parity), ("live", live), ("parked", 0.)):
        result = receipt["settings"][label]
        totals = []
        for arm in result["arms"]:
            hits = 0
            assert [row["owner_row"] for row in arm["records"]] == owners[2:]
            for row in arm["records"]:
                bank = np.asarray(row["bank"])
                assert bank.sum() == receipt["shots_per_spoke_per_arm_per_setting"]
                counts = bank.sum(axis=1)
                hits += int(counts.sum() - counts.trace())
            assert hits == arm["changes"]
            totals.append(hits)
        measured = (totals[0] - totals[1]) / (4 * receipt["shots_per_spoke_per_arm_per_setting"])
        assert abs(result["estimate"] - measured) < 1e-12
        assert result["interval_99"][0] <= predicted <= result["interval_99"][1]
        assert abs(predicted - (result["arms"][0]["change_probability"]
                                - result["arms"][1]["change_probability"])) < 2e-12
    print(f"Holder history gives energy {(-16/9)*parity:.10f} and live contrast {live:.10f}.")


def scattering_check(path, words, frame, h18, incident_numerators, tag, gain):
    receipt = read(path)
    assert receipt["manifest_sha256"] == PIN
    frozen = read(MASS / "released_source/central-variance.json")
    groups = {}
    for i, w in enumerate(words):
        key = (w[:2],tuple(sorted(w[2:4])),tuple(sorted(w[4:])))
        groups.setdefault(key,[]).append(i)
    density, energy = [], []
    for mixture in (frozen, frozen["independent_comparison"]):
        start = np.zeros(len(words))
        for j, ids in enumerate(groups.values()):
            start[ids] = float(F(mixture["selector_weights"].get(str(j),"0")))/len(ids)
        energy.append(h18.diagonal() @ start / 18)
        density.append((frame**2) @ ((frame**2).T @ start))
    mixed = (density[0]+2*density[1])/3
    balanced = (energy[1]*density[0]-energy[0]*density[1])/sum(energy)
    E = (energy[0]+2*energy[1])/3
    assert abs(E-receipt["held_energy_contrast"]) < 1e-13
    incident = incident_numerators/81
    assert abs(mixed@incident) < 1e-13 and abs(mixed@(incident**2)-7*E/729) < 1e-13
    # Sixth time derivative of a two-stock occupation from its own Hamiltonian.
    def sixth(q):
        bias = (8*(incident+float(q))+16)/18
        return float(gain) * mixed @ ((1+bias*bias)**2/2)
    divided = sum(sixth(x)/float(np.prod([x-y for y in tag if y!=x])) for x in tag)
    exact_ratio = gain*3*F(4,9)**4*F(7,729)
    assert exact_ratio == F(7168,14348907) and abs(divided-float(exact_ratio)*E)<2e-13
    for dwell in receipt["dwells"]:
        # Exponentiate the exact two-word Hamiltonian spectrally at each flux,
        # keeping the additive diagonal energy: no trigonometric producer formula.
        def swapped(f):
            local = np.array([[.5+f*f/18, -.5],[-.5,.5+(f+4)**2/18]])
            e,v = eigh(local,driver="evd")
            return abs((v[1]*np.exp(-1j*dwell*e))@v[0])**2
        response = np.array([swapped(f+float(tag[-1]))-swapped(f) for f in incident])
        for pair, group in ((mixed,"held"),(balanced,"equal_energy_controls")):
            field = gain*(pair@response)
            result = receipt[group][str(dwell)]
            lo,hi = result["far_field_contrast"]
            assert lo-2e-14 < field < hi+2e-14
            if group == "held":
                n = receipt["copies_per_bank"]
                contrast = 0
                for a,sign in (("higher",1),("reference",-1)):
                    for flag,name in ((0,"blank"),(1,"tag")):
                        entries = result[f"flux_pairs_{flag}"]
                        counts = result[f"{a}_{name}"]
                        assert sum(counts) == n
                        hits = sum(c for (x,y),c in zip(entries,counts) if F(y)-3*F(x)-flag*F(314,729)>F(2,9))
                        contrast += sign*(2*flag-1)*hits
                estimate = contrast/n
                radius = sqrt(2*log(400)/n)+4*(1e-6/2+1e-7)
                bands = [floor((estimate-radius)*float(gain)*1e8)/1e8,ceil((estimate+radius)*float(gain)*1e8)/1e8]
                assert bands == result["field_from_counts_99"]
            print(f"Far receiver {group}, dwell {dwell}: {float(field):+.10f}.")
    print(f"Far sixth derivative, second incident-flux divided difference per energy: {exact_ratio}.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with scientific assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scattering-receipt",type=Path,default=CLOCK/"material_scattering/result.json")
    args = parser.parse_args()
    owners, edges, words, fields, _, h18, levels, frame = chamber()
    incident, tag, gain = optical(owners, edges, fields)
    holder_check(owners, edges, words, h18, levels, frame)
    entropy_check(levels, frame, fields, incident)
    scattering_check(args.scattering_receipt, words, frame, h18, incident, tag, gain)
