"""Station, custody, winding and conditional recoil readings. Offline replay."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate, pairwise
from math import cos, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from .all_wait import trial, all_wait
from .recoil import comparison
from .transfer import blocks, CONTACT, dial, electric, I

HERE = Path(__file__).resolve().parent
OW = HERE.parents[1]
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def load(path, digest):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def reference(b, duty):
    # Ordered on the stopped ring, from 1557806145. Triplet of exterior colours balances L.
    words = [5,0,4,1,2,0,0,0,3,0]
    flux = [b+q for q in accumulate(CHARGE_THIRDS[v] for v in words)]
    assert flux[-1] == b and (sum(flux) == 0) == (b == F(3,2))
    results = {}
    for tag, target in (("L",5), ("U",4)):
        if target == 4:
            for i in (1,0,1):
                op = swap_term(words[i],words[i+1],flux[i])
                words[i],words[i+1],flux[i] = op.left,op.right,op.flux
        assert words[:2] == [target,0]
        assert flux == [b+q for q in accumulate(CHARGE_THIRDS[v] for v in words)]
        moved = swap_term(words[0],words[1],flux[0])
        assert moved.flux == b and moved.right == target
        delta = duty*(flux[0]**2-moved.flux**2)/18
        readings = []
        for time in (pi/2, pi):
            omega = sqrt(1+delta*delta)
            hit = (1-cos(time*omega))/(2*omega**2)
            readings.append([hit, -2*float(delta)*hit])
        results[tag] = dict(left_flux=str(flux[0]), right_flux=str(moved.flux),
                            price_left_minus_right=str(delta), transfer_and_signed=readings)
    return {"incoming":str(b), **results}


def compact(p, b, duty):
    prices = np.array([float(duty*(b*b+sum(row))) for row in electric(p,b)])
    h = (np.array(CONTACT)+np.diag(prices))/18
    vals, vec = np.linalg.eigh(h)
    weights = vec[:,0]**2
    groups = (2/3-weights if p else weights-1/3)
    return dict(winding=str(b), energy=vals[0], groups=groups.tolist(), matrix=h)


def scrambled():
    # Equal cyclic preparation, with the exceptional weak recorded then forgotten.
    # Copying the exceptional group on the selected line instead keeps its nonuniform weights.
    from .transfer import charge_words
    words = np.array([w for i in I for w in charge_words(0,i)])
    assert words.shape == (81,9) and not np.any(words.sum(axis=1))
    assert not np.any(words.sum(axis=0))
    return dict(equal_mixture_middle=0, vacant_middle=0, triple_cut_squares_sum=int(
        np.sum(words[:,3:6].sum(axis=1)**2)), vacant_squares_sum=0)


def winding(duty, receipt):
    settings = {}
    for tag, p, turns in (("N",0,(-1,F(-1,2),0,F(1,2),1,F(-3,2),F(3,2))),
                          ("P",1,(-1,-2,F(-3,2)))):
        table = []
        for b in turns:
            r = compact(p,b,duty)
            h = r.pop("matrix")
            if duty == 1 and b == -p:
                old = receipt[("neutral","positive")[p]]["matrix_x54"]
                assert np.max(abs(h*54-old)) < 1e-10
            if not p:
                assert (r["groups"][1] > 0) == (b == 0)
            table.append(r)
        settings[tag] = table
    n = settings["N"][2]["energy"]
    a,b = [v["energy"] for v in settings["P"][:2]]
    assert abs(a-b)<1e-12 and n>a
    if duty == 1:
        assert abs(n-a-receipt["transfer"]["ideal"]["release"])<1e-9
    settings["stopped_release"] = n-a
    return settings


def history(p,duty,n):
    # A second implementation by a Hermitian matrix, used for finite probabilities.
    h = np.zeros((27,27),dtype=complex)
    x = float(dial(n)/2)
    z = complex(x,sqrt(max(0,1-x*x)))
    for gap, matrix in enumerate(blocks(p,duty)):
        i = slice(3*gap,3*gap+3)
        j = slice(3*((gap+1)%9),3*((gap+1)%9)+3)
        h[i,i] = np.array(matrix,dtype=float)
        h[i,j] = -np.eye(3)*(z.conjugate() if gap == 0 else 1)/2
        h[j,i] = h[i,j].conj().T
    return np.linalg.eigh(h)


def custody(p, duty, data):
    trials = []
    for n in range(4):
        e,v = history(p,duty,n)
        assert abs(e[0]-data["energies_x1e65"][n][0]/1e65)<1e-12 and e[1]-e[0] > .1
        g = v[:,0].reshape(9,3)
        word = trial(p,duty,n,v[:,0],data["energies_x1e65"][n][0])
        if n == 0:
            rest = g.copy()
            ready = word
        bound = all_wait(ready,word,n)
        if p:
            del bound["shell_signed_margins_x1e8"]
        else:
            assert min(bound["shell_signed_margins_x1e8"]) > 0
        k = np.arccos(float(dial(n)/2))
        # Origin at the leftmost rank. Moving that rank to the right closes gap 1.
        positions = np.arange(9)[None,:] + (
            (np.arange(9)[:,None] != 0) & (np.arange(9)[None,:]>=np.arange(9)[:,None]))
        kicked = rest*np.exp(1j*k*positions.mean(axis=1))[:,None]
        accept = abs(np.vdot(g,kicked))**2
        weights = abs(g)**2
        assert accept>.999 and np.min(weights)>0
        w = abs(g)*[8,1,8]
        measured = 6 + sum(np.dot(w[:,i],w[:,j]) for i in I for j in I if i!=j)/np.sum(w*w)
        assert 7 < measured <= 8
        # Dephase the minority label just before the terminal contacts. The six
        # weak-position contacts per word survive. The two minority exchanges do not.
        groups = (2/3-weights.sum(axis=0) if p else weights.sum(axis=0)-1/3)
        shells = np.zeros(6)
        for a, pos in enumerate(positions):
            for i in I:
                signed = (2/3-np.eye(3)[i] if p else np.eye(3)[i]-1/3)
                for j,r in enumerate(abs(pos-pos[4])):
                    shells[r] += weights[a,i]*signed[j//3]/3
        assert abs(sum(shells)-p) < 1e-10
        if not p:
            assert min(shells[:2]) > 0 > max(shells[2:])
        trials.append(dict(dial=n,line_success=accept, group_charges=groups.tolist(),
                           median_shells=shells.tolist(), joint_score=measured, copied_score=6,
                           all_wait_without_line_filter=bound))
    return trials


def rounded(obj):
    if isinstance(obj,dict):
        return {k:rounded(v) for k,v in obj.items()}
    if isinstance(obj,list):
        return [rounded(x) for x in obj]
    return float(f"{obj:.9g}") if isinstance(obj,(float,np.floating)) else obj


def study():
    load(OW.parent/"runs/level202-r7904/manifest.json", MANIFEST)
    prior = load(HERE.parent/"triple_balance/readings.json",
                 "ed80fad5388f1cf5fe340e6b627356ec9ff0510eb4678014904a93ab2930052d")
    receipt = load(HERE.parent/"return_threshold/blocks.json",
                   "ad18cf31eee082496170d137e4d2855a029ea24d6163c0c5c2c76ba84093bcf0")
    gates = load(OW/"row_02/charged_recoil_grating/closed-enrollment.json",prior["gates"])
    assert prior["exchange"] == CONTACT and MANIFEST == prior["manifest"] == receipt[
        "manifest_sha256"] == gates["manifest_sha256"]
    ring = prior["stations"]
    hand = (1557806863,1557806861)
    actual = {tuple(edge[:2]) for edge in gates["oriented_gates_owner_peer_slots_rank_receipts_flux"]
              if edge[4]>0}
    assert {*pairwise(ring+ring[:1]), (1557806850,1557806862), hand} <= actual
    results = []
    for duty in (F(1),F(1,2)):
        result = comparison(duty)
        result["weak"] = [reference(F(i,2),duty) for i in range(1,6)]
        result["compact"] = winding(duty,receipt["stopped"])
        for p,tag in enumerate(("N","P")):
            result[tag]["readings"] = custody(p,duty,result[tag])
        results.append(result)
    return rounded(dict(release="20261203-electric-seams-v1", manifest_sha256=MANIFEST,
                        followup_sha256=sha256((HERE/"FOLLOWUP.md").read_bytes()).hexdigest(),
                        design_sha256=sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
                        stations=ring, hand=list(hand), controls=scrambled(), results=results))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    answer = study()
    if sys.argv[1:] == ["--verify"]:
        assert answer == json.loads((HERE/"receipt.json").read_text())
        print("Verified signed weak charge reference, joint custody and shared recoil tests.")
    else:
        print(json.dumps(answer,indent=2))
