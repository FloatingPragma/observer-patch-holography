"""OW-01. Can a formed unit fragment against a fractional colour background?"""

import argparse
from hashlib import file_digest
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import (
    DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write,
)
from ..regional_moments import calibrated_turns


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
OUT = HERE / "results.json"
SOURCE, PARTNER = 1430275750, 1430275929
C = (1430275751, 1430275756, 1430275745)
LINKS = ((SOURCE, PARTNER), (SOURCE, C[0]), (SOURCE, C[1]), (C[1], C[2]))
SHOTS, SEED = 32768, 2026120301
LOWER, UPPER = WEAK_DOWN, WEAK_UP
DIM = len(LOADS)


def hash_file(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def archive(material):
    rel = "runs/level202-r3000/level202-central.json"
    receipt_file = next(p for p in (LAW / rel, LAW / "v3" / rel) if p.is_file())
    receipt = json.loads(receipt_file.read_text())
    names = ["keys.u64", "rows.u8", "neighbors.u32", "reverse.u8", "core-mask.u8"]
    pins = {k: receipt["inputs_sha256"][k] for k in names}
    for name, digest in pins.items():
        assert hash_file(material / name) == digest, name
    n = receipt["buffered_owners"]
    keys, rows, neighbors, reverse, core = [
        np.memmap(material / name, mode="r", dtype=dt, shape=shape)
        for name, dt, shape in zip(names, ("<u8","u1","<u4","u1","u1"),
                                   ((n,), (n,48), (n,3), (n,3), (n,)), strict=True)
    ]
    index = {x: int(keys.searchsorted(np.uint64(x))) for x in (SOURCE, PARTNER, *C)}
    for x, k in index.items():
        assert keys[k] == x and rows[k,47] == core[k] == 1 and rows[k,1] == 1
    observed = []
    for a,b in LINKS:
        i,j = index[a],index[b]
        s, = np.where(neighbors[i] == j)[0]
        t = int(reverse[i,s])
        assert neighbors[j,t] == i and reverse[j,t] == s
        l,r = rows[i],rows[j]
        u,v = int(l[4+s]),int(r[4+t])
        ranks = [int(z[8+2*w]) + (int(z[9+2*w])<<8) for z,w in ((l,s),(r,t))]
        flag = u >> 4
        assert ranks[0] == ranks[1] != 0 and flag == v >> 4
        assert (u & 3, (u >> 2) & 3) == ((v >> 2) & 3, v & 3)
        assert l[7] >> s & r[7] >> t & 1
        observed.append({"observers":[a,b], "reciprocal_slots":[int(s),t], "rank":ranks[0],
                         "paired_primary_bytes":[u,v]})
    assert observed[0]["paired_primary_bytes"] == [18,24] and observed[0]["rank"] == 13
    assert all(rows[index[x],0] == 1 for x in C)
    follow = []
    for site,i in index.items():
        for s in range(3):
            byte = int(rows[i,4+s])
            depth = int(rows[i,8+2*s]) + (int(rows[i,9+2*s])<<8)
            if depth > 13:
                j = int(neighbors[i,s])
                t = int(reverse[i,s])
                rr = rows[j]
                partner = int(keys[j])
                mirror = int(rr[4+t])
                assert rr[47] == core[j] == 1
                assert neighbors[j,t] == i and reverse[j,t] == s
                assert int(rr[8+2*t])+(int(rr[9+2*t])<<8) == depth
                assert byte >> 4 == mirror >> 4 == 0 and byte & 3 == 1
                assert (byte & 3, (byte >> 2) & 3) == ((mirror >> 2) & 3, mirror & 3)
                follow.append({"observers":[site,partner],"slots":[s,t],"rank":depth,"bytes":[byte,mirror]})
    return {"archive_release":receipt["release"], "address_base":receipt["key_offset_base"],
            "run_receipt_sha256":hash_file(receipt_file), "authenticated_input_sha256":pins,
            "connection_records":observed, "later_quiet_contacts":follow}


def native_support(q3):
    columns = list(product(range(DIM), repeat=2))
    strict = []
    quiet = []
    for a,b in columns:
        written = charged_write(a,b)
        assert sum(abs(amp)**2 for amp in written.values()) == 1
        if abs(LOADS[a]-LOADS[b]) == 2:
            for (_, collar, x, y),amp in written.items():
                assert amp and abs(collar) == 2
                strict.append((a,b,x,y))
                assert q3[a]+q3[b] == q3[x]+q3[y]
                assert (q3[x]-q3[a])%3 == (q3[y]-q3[b])%3 == 0
        else:
            quiet.append(written)
    # Independent column-support test: V*V restricted to the quiet output
    # rows is the identity on its complete domain, not a sampling claim.
    assert len(quiet) == 47 and len(strict) == 8
    assert len(set().union(*quiet)) == sum(map(len, quiet))
    stock_rotation = np.diag(np.exp(2j*np.pi*np.asarray(q3)/3))
    # An independently specified primitive block move can act arbitrarily
    # inside any of these factors, and still commute with the centre.
    assert all(np.allclose(stock_rotation[np.ix_(g,g)], np.eye(len(g))*stock_rotation[g[0],g[0]])
               for g in ((0,), (1,2,3), (UPPER,LOWER), (DOUBLE,)))
    assert charged_write(LOWER, LOWER).keys() == {(0,0,LOWER,LOWER),(1,0,LOWER,LOWER)}
    return {"primary_columns":49, "completed_quiet_identity_columns":len(quiet),
            "strict_nonzero_coin_material_rows":len(strict),
            "primary_lower_lower_unchanged_net_in_thirds":2*q3[LOWER]}


def add(a, b):
    out = a.copy()
    for word,value in b.items():
        out[word] = out.get(word, 0j) + value
    return out


def inner(a, b):
    return sum(np.conjugate(a.get(k, 0j))*v for k,v in b.items())


def scale(a, z):
    return {k:z*v for k,v in a.items()}


def det():
    for word in permutations((1,2,3)):
        order = sum(a>b for i,a in enumerate(word) for b in word[i+1:])
        yield word, (-1)**order/np.sqrt(6)


def seed_inputs():
    # Two orthogonal archived collar/coin rows accompany the native singlet.
    emitted = charged_write(DOUBLE, VACANT)
    banks = {}
    for (coin, collar, stock, held), coef in emitted.items():
        for col, amp in det():
            banks.setdefault((coin,collar), {})[(stock,*col,held)] = float(coef)*amp
    assert abs(sum(inner(v,v) for v in banks.values())-1) < 1e-14
    return banks


def prepared_control(banks, q3):
    # On the four site factors exchange orthogonal rays L Omega and UUUU.
    # Both are electrically neutral, have 4 singles, and are global SU(3)
    # singlets. This changed-law operation does not use the herald.
    a = {(LOWER,*col):amp for col,amp in det()}
    b = {(UPPER,)*4:1.}
    assert abs(inner(a,a)-1)<1e-14 and inner(a,b)==0
    assert all(sum(q3[k] for k in w)==0 and all(LOADS[k]==1 for k in w) for w in (a|b))
    # A cyclic permuter of the 3 colour labels has determinant +1.
    cycle = {1:2,2:3,3:1}
    assert {(w,*(cycle[k] for k in c)):v for (w,*c),v in a.items()} == a
    ans = {}
    for record, vec in banks.items():
        out = {}
        for h in (UPPER,LOWER):
            arm = {w[:-1]:v for w,v in vec.items() if w[-1]==h}
            diff = inner(a,arm) - inner(b,arm)
            new = add(arm, add(scale(a,-diff), scale(b,diff)))
            assert abs(inner(new,new)-inner(arm,arm))<1e-14
            for w,v in new.items():
                out[(*w,h)] = v
        ans[record] = out
    return ans


def spectral_meter(q3):
    # A five-setting phase cycle resolves -3, 0 and +1 thirds with the
    # same turn convention. No fragment-dependent basis is used.
    spectrum = sorted(set(q3))
    response = np.array([
        np.abs(sum(np.exp(2j*np.pi*t*(np.asarray(q3)-k)/5) for t in range(5))/5)**2
        for k in spectrum
    ])
    np.testing.assert_allclose(response, np.equal.outer(spectrum,q3), rtol=0, atol=1e-13)
    return spectrum, response


def report(banks, q3, meter, effect, rng):
    baseline = (0,1,1,1)
    groups = {UPPER:{},LOWER:{}}
    independent = {UPPER:{},LOWER:{}}
    assert len(meter) == 3
    for vec in banks.values():
        for word,value in vec.items():
            prob = abs(value)**2
            if prob < 1e-28:
                continue
            # Both copies of the matter use the same coherent phase meter.
            # Diagonal outcome effects allow this contraction in the code basis.
            for indices in product(range(len(meter)), repeat=4):
                p = prob * np.prod([effect[j,k] for j,k in zip(indices,word[:4],strict=True)])
                if p < 1e-25:
                    continue
                q = tuple(meter[j]-b for j,b in zip(indices,baseline,strict=True))
                dist = groups[word[-1]]
                dist[q] = dist.get(q, 0.0) + p
            q = tuple(q3[k]-b for k,b in zip(word[:4],baseline,strict=True))
            check = independent[word[-1]]
            check[q] = check.get(q,0.) + prob
    for h,bank in groups.items():
        assert bank.keys() == independent[h].keys()
        np.testing.assert_allclose(list(bank.values()), [independent[h][k] for k in bank], atol=1e-14)
    keys = [(held,regional) for held,dist in groups.items() for regional in sorted(dist)]
    p = np.array([groups[h][d] for h,d in keys])
    np.testing.assert_allclose(p.sum(),1,rtol=0,atol=1e-14)
    counts = rng.multinomial(SHOTS, p/p.sum())
    return [{"partner":"upper" if h==UPPER else "lower", "regional_excess_thirds":d,
             "exact_joint_probability":round(float(prob),14), "count":int(n)}
            for (h,d),prob,n in zip(keys,p,counts,strict=True)]


def run(auth):
    _, _, q3 = calibrated_turns()
    meter, response = spectral_meter(q3)
    finite = native_support(q3)
    rng = np.random.default_rng(SEED)
    native = seed_inputs()
    control = prepared_control(native,q3)
    a = report(native,q3,meter,response,rng)
    b = report(control,q3,meter,response,rng)
    for table, target in ((a,(-3,0,0,0)),(b,(0,-1,-1,-1))):
        assert [(x["partner"],x["regional_excess_thirds"],x["exact_joint_probability"]) for x in table] == [
            ("upper",target,.5), ("lower",(0,0,0,0),.5)]
    return {"law":"Reciprocal Seam", "scope":"Fixed-preparation finite test of completed primary repair"
            " and a changed-law fragmentation control on the same calibrated code. No field or spatial index.",
            "formation":[SOURCE,PARTNER], "measurement_sites":[SOURCE,*C], "archive":auth,
            "prepared_reference_charges_in_thirds":[0,1,1,1], "local_spectral_meter_thirds":meter,
            "local_meter_response_by_stock":np.rint(response).astype(int).tolist(),
            "support_audit":finite, "shots_per_arm":SHOTS, "seed":SEED, "observer_joint_records":
            {"native_completed_quiet_services":a,"changed_law_four_site_exchange":b}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--material", type=Path, help="Optional authenticated original Level 202 material replay.")
    option = parser.add_mutually_exclusive_group(required=True)
    option.add_argument("--write", action="store_true")
    option.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    stored = json.loads(OUT.read_text()) if OUT.exists() else {}
    auth = archive(args.material) if args.material else stored["archive"]
    assert not args.write or args.material, "Archival replay is required for new receipts"
    data = json.dumps(run(auth), indent=2, sort_keys=True, allow_nan=False)+"\n"
    if args.write:
        OUT.write_text(data)
    else:
        assert OUT.read_text()==data, "Recorded comparison differs from replay"
    print("Row 1 fragmentation records verified" if args.verify else OUT)


if __name__=="__main__":
    main()
