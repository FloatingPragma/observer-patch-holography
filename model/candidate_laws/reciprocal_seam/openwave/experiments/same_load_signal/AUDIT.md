# Independent check of the three same-load comparisons

Reviewed 12 December 2026. The charge labels stay local until the terminal analysis. The question here is whether the pointer and the remote detector can jointly certify a coherent comparison with the declared help. [Method](PROOF.md) · [Record summary](comparison.json) · [Outcome weights](readings.json)

**Pass for assisted recovery on the specified apparatus.** The independent arithmetic below reproduced all six crossing surveys and 140 numbers at the chosen waits within 5.01 × 10⁻¹². All 70 directed banks with and without the report agree with the announced scores. The authors’ mounted replay, four tests and Lean checks also passed. I checked release `20261203-electric-seams-v1` at Level 1, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The hashes of the reviewed receipts are `d3644420cba70fbea066d52fcc0fb88176f600659bbd29181ee3f0e4f59e645a` for the comparison and `cd1533f1850c6ff283b662bb8a5461e2bbc9cdfbd86ae8ca64852533c79ff61c` for the outcome weights.

The critical example is 10–11 with 25–66. At count 207 the two settings give only a lower bound of 0.46193. The third setting certifies 0.596949, safely above the product-mixture ceiling. Erasing the terminal bit from the report or dephasing before the wait gives 0.38216 in the forward direction. The blank versus both nonblank outputs have opposite cross terms in the two columns of the disclosed analyzer. Weighting them by their signs therefore recovers the coherence in joint comparisons. Summing them without the bit cancels it. Reversing roles changes the dephased value. The first crossing refers to the two-setting bound. For instance, for 1–3 and 10–11 the three-setting overlap already exceeds one half at 64.

The 1/2 ceiling applies to channels that measure the encoded input and prepare from that classical answer, with the reference private and the stated quantum readouts trusted. It excludes neither assistance by correlations already present in the field nor an explanation relying on the terminal report. Sharp-label discrimination survives dephasing. The pointer witness alone cannot identify transport of the same material stock or free mass, determine a universal velocity from the number of links, or certify a signal at all times. The archived journals end well before the selected witnesses. These records are calculated on continuing copies. No grade or filing change follows.

## Reproduction from the archived sphere

I used the sphere extract and the six endpoint addresses of the three chosen contacts. The check below has no imports of the producer, its visibility estimator, Collider, or the released-onset code. It constructs faces by following the local cyclic orders and joining darts at missing seams. The 105-by-105 real response gives the electric projectors directly. The common phase scale is 1/12 from c2 and c4, taking charge three in raw thirds. I retained the c5 vacuum, the common hop convention and the [dressed overlap identity](../../row_23/released_onset/PROOF.md). These are shared hypotheses. The calculation is independent of the estimated phase and visibility banks.

Run in this directory with NumPy and NetworkX.

~~~python
from pathlib import Path
from hashlib import sha256
import json, itertools as it
import numpy as np
import networkx as nx

res = json.load(open("comparison.json"))
extract = Path("../../../runs/level1-seed2026120113.npz")
assert sha256(extract.read_bytes()).hexdigest() == res["source"]["archive_sha256"]
with np.load(extract) as raw:
    n = raw["neighbors"].tolist()
    masks = raw["primary_rows"][:,7]
g = nx.Graph()
for u, row in enumerate(n):
    for j,v in enumerate(row):
        if masks[u] >> j & 1 and masks[v] >> n[v].index(u) & 1:
            g.add_edge(u,v)
edges = sorted(tuple(sorted(e)) for e in g.edges)
darts = nx.Graph()
for u,row in enumerate(n):
    for v in row:
        darts.add_edge((u,v),(v,n[v][(n[v].index(u)+1)%3]))
        if v not in g[u]:
            darts.add_edge((u,v),(v,u))
faces = list(nx.connected_components(darts))
C = np.array([[int((u,v) in f)-int((v,u) in f) for f in faces] for u,v in edges])
H = (C * (6/np.array(list(map(len,faces))))) @ C.T
e,V = np.linalg.eigh(H)
assert H.shape==(105,105) and sum(e>1.e-9)==26
seams = [(1,3),(10,11),(25,66)]
v = V[[edges.index(x) for x in seams],-26:]
angle = np.arccos(1-e[-26:]/18)
n = np.arange(1025)[:,None]
F = (v*(np.sin(n*angle)/np.sin(angle))[:,None,:] @ v.T
     + n[:,:,None]*(np.eye(3)-v@v.T))/12
L = v*((1-np.cos(n*angle))/np.sin(angle))[:,None,:] @ v.T / 12
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1,-1])
def axis(x):
    return np.sign(x)*[X,Y][abs(x)-1]
err = []
for s in res["studies"]:
    i,j = s["pair"]
    k = 3-i-j
    assert min(nx.shortest_path_length(g,a,b) for a in seams[i] for b in seams[j]) == s["closest_enrolled"]
    score = []
    for a,b in [(i,j),(j,i)]:
        t = np.array([0,1])
        z = np.exp(-L[:,a,a,None]-1j*(F[:,a,a,None]+2*F[:,a,k,None]*t))
        contrast = z*(1-np.exp(-2j*F[:,a,b,None]))/2
        if not s["announce"]:
            contrast = contrast.mean(axis=1,keepdims=True)
        score.append(np.maximum(abs(contrast.real),abs(contrast.imag)).mean(axis=1))
    q = np.mean(score,axis=0)
    certified = np.flatnonzero(q>.5)
    assert s["failures"]==1025-len(certified)
    assert s["peak"]==np.argmax(q)
    assert s["first"]==(certified[0] if len(certified) else None)
    for test in s["tests"]:
        m = test["n"]
        err.append(abs(q[m]-test["bound"]))
        terms = []
        for t in [0,1]:
            x,y = test["axes"][t if s["announce"] else 0]
            A,B = np.kron(axis(x),Z),np.kron(Z,axis(y))
            val,vec = np.linalg.eigh(A+B)
            assert np.allclose(val,[-2,0,0,2])
            r = vec[:,-1]
            assert np.allclose(np.linalg.svd(r.reshape(2,2),compute_uv=False),2**-.5)
            W = np.full((4,3),t)
            W[:,[i,j]] = list(it.product([0,1],repeat=2))
            d = W[:,None,:]-W[None,:,:]
            z = np.exp(-1j*np.diag(W@F[m]@W.T))
            rho = np.outer(z,z.conj())*np.exp(-np.sum((d@L[m])*d,axis=-1))/4
            assert min(np.linalg.eigvalsh(rho))>-1.e-10
            terms.append([r.conj()@R@r for R in [rho]+[
                rho*np.equal.outer(W[:,a],W[:,a]) for a in [i,j]]])
        comp = np.mean(terms,axis=0)
        err.extend(abs(comp-[test["overlap"],*test["dephased"]]))
print(len(err),max(err))
assert len(err)==140 and max(err)<1.e-9
~~~

## Check of the pointer signs

I also checked the published digitized outcomes directly, counting both nonblank channels. This calculation tests the signs and the effect of withholding the terminal report independently of the mode calculation above. Run it in the same directory.

~~~python
import json
obs = json.load(open("readings.json"))
res = json.load(open("comparison.json"))
assert len(obs["banks"]) == 70
for study,n,a,b,banks in obs["banks"]:
    s = res["studies"][study]
    rev = int(a!=s["pair"][0])
    assert [a,b] == (s["pair"][::-1] if rev else s["pair"])
    t, = [r for r in s["tests"] if r["n"]==n]
    assert len(banks)==len(t["axes"])==1+int(s["announce"])
    for marked,reported in [(0,1),(0,0),(1,1)]:
        total = 0
        for branch,(x,y) in zip(banks,t["axes"]):
            if rev:
                x,y=y,x
            signs = [x,y,x*y*(1 if abs(x)==abs(y) else -1)]
            for j,joint in enumerate(branch[marked]):
                contrast = norm = 0
                for port,R in enumerate(joint):
                    for r,B in enumerate(R):
                        for z,p in enumerate(B):
                            assert p>=0
                            norm+=p
                            flips = r + (z>0) + (signs[j]<0)
                            flips += bool(reported and j!=1 and port!=0)
                            contrast+=(-1)**flips*p
                assert abs(norm-obs["denominator"])<=9
                total+=contrast/obs["denominator"]
        hit = (1+total/len(banks))/4
        target = t["overlap"] if reported and not marked else t["dephased"][rev]
        assert abs(hit-target)<2.e-11
~~~
