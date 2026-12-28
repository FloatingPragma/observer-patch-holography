"""Independently read the archived notebooks and certify every single-site obstruction."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from struct import unpack_from
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent


def words(packet, key, size):
    data = packet.read(key)
    lengths = unpack_from("<" + str(size) + "I",data)
    p = 4*size
    sections = []
    for n in lengths:
        sections.append(data[p:p+n])
        p += n
    assert p == len(data)
    return sections


def next_sides(cold, preparation):
    result = []
    for earlier, later in zip(cold,preparation,strict=True):
        debits = [b & 7 for b in earlier+later if b & 7 < 3]
        result.append((debits[-1]+1)%3)
    return result


def parity_basis(near):
    size = len(near)
    eq = []
    for u, neighbours in enumerate(near):
        row = 1 << u   # three outgoing directions, modulo two
        for v in neighbours:
            if v < size:
                row ^= 1 << v
        eq.append(row)
    original = list(eq)
    pivot = []
    for j in range(size):
        i = len(pivot)
        k = next((k for k in range(i,size) if (eq[k] >> j)&1),None)
        if k is None:
            continue
        eq[k],eq[i] = eq[i],eq[k]
        for k in range(size):
            if k != i and (eq[k] >> j)&1:
                eq[k] ^= eq[i]
        pivot.append(j)
    free = sorted(set(range(size))-set(pivot))
    checks = []
    for j in free:
        x = 1 << j
        for row,k in zip(eq,pivot):
            if (row >> j)&1:
                x |= 1 << k
        assert all((row & x).bit_count()%2 == 0 for row in original)
        checks.append(x)
    signs = [sum(((x>>u)&1)<<i for i,x in enumerate(checks)) for u in range(size)]
    assert all(signs) and len(free)+len(pivot) == size
    assert len(set(signs[j] for j in free)) == len(free)
    return dict(rank=len(pivot),basisSupports=[[u for u in range(size) if (x>>u)&1]
                 for x in checks],pivotColumns=pivot,freeColumns=free,siteSignatures=signs)


def reading(near,x,hands,mod):
    total = 0
    for u,h in enumerate(hands):
        for v in near[u][:h]:
            total += x[u] - (x[v] if v < len(near) else 0)
    return total % mod


def signature(near,basis,h):
    z = 0
    for q,support in enumerate(basis):
        x = [int(u in support) for u in range(len(near))]
        z |= reading(near,x,h,2)<<q
    return z


def decode(archive,key,r,reported,gauge,near):
    page = reported["meta"]
    raw = archive.read(f"{key}/reader-{r}.bin")
    openings, cur, base = [],page["coldCredit"],0
    for lo,hi in page["scans"]:
        cur += sum((b&7) >= 3 for b in raw[base:lo])
        segment = raw[lo:hi]
        who = [i for i,b in enumerate(segment) if b&7 == page["peerCode"]]
        assert len(who) == 1 and hi-lo in (5,6)
        i = who[0]
        openings.append(dict(credit=cur+sum((b&7)>=3 for b in segment[:i+1]),
                             entry=page["coldLength"]+lo+i+1))
        cur += sum((b&7)>=3 for b in segment)
        base = hi
    origins = list(range(len(near))) + [0,11]
    assert len(openings) == len(origins)+1 and base == len(raw)
    digits = []
    for j,u in enumerate(origins):
        interval = openings[j+1]["credit"]-openings[j]["credit"]
        gain = gauge[u]["gain"][int(r==11)]
        [d] = [k for k in range(3 if j < len(near) else 2) if 1<=interval-k*gain<=5]
        digits.append(d)
    assert reported["decidedAt"] == openings[len(near)]
    peer = len(near)+int(r==0)
    assert reported["peerReadAt"] == openings[peer+1] and reported["peerParity"] == digits[peer]
    return digits[:len(near)],digits[peer]


def audit():
    book = HERE/"paid.zip"
    science = json.loads((HERE/"results.json").read_bytes())
    assert sha256(book.read_bytes()).hexdigest() == science["paidArchiveSHA256"]
    projections = []
    archives = []
    with ZipFile(book) as archive:
        for row in science["runs"]:
            seed = row["seed"]
            near = row["apparatus"]["near"]
            ref = parity_basis(near)
            assert ref["rank"] == 28
            cold = words(archive,f"{seed}/cold.bin",len(near))
            blank = next_sides(cold,[b""]*len(cold))
            basis, site = ref["basisSupports"],ref["siteSignatures"]
            start = signature(near,basis,blank)
            x = science["sitePotential"]
            assert row["initial"] == reading(near,x,blank,science["modulus"])
            active = []
            for u,wanted in enumerate(site):
                f = words(archive,f"{seed}/single-{u}.bin",len(near))
                hands = next_sides(cold,f)
                # Confirm this was an actual single injection to u, measured
                # with the local conservation balance at *every* station.
                for h,raw in enumerate(f):
                    assert sum(1 if b&7 < 3 else -1 for b in raw) == int(h==u)
                assert signature(near,basis,hands)^start == wanted
                assert (reading(near,x,hands,6480)-row["initial"])%6480 == x[u]
                active.append(sum(len(b) for b in f))
            observed = {}
            for name,arm in row["arms"].items():
                tag = f"{seed}/{name}"
                paid = words(archive,tag+"/preparation.bin",len(near))
                h = next_sides(cold,paid)
                for u,raw in enumerate(paid):
                    assert sum(1 if b&7<3 else -1 for b in raw) == sum(
                        stage.get(str(u),0) for stage in arm["stages"])
                z = reading(near,x,h,6480)
                sig = signature(near,basis,h)^start
                for r in (0,11):
                    sheet = arm["reading"][str(r)]
                    assert sheet["meta"]["peerCode"] == 3+row["apparatus"]["incoming"][r].index(11-r)
                    digits,reported_parity = decode(archive,tag,r,sheet,science["pulseCalibration"],near)
                    assert [(d+1)%3 for d in digits] == h
                    assert z == sheet["z"] and z%2 == reported_parity
                assert (z-row["initial"])%6480 == arm["delta"]
                observed[name]=sig
            assert observed["odd"] != 0 and observed["pair"] == observed["double"] == 0
            assert observed["triple"] == observed["neighbours"] == observed["odd"]
            assert observed["six"] == observed["distinct_halves"] == observed["simultaneous"] == 0
            assert observed["even"] != 0
            projections.append(ref)
            archives.append(dict(seed=seed,checksOnIndividualGrants=len(site),
                                 individualGrantEntryCounts=active,measuredDeltas=observed))
    assert projections[0] == projections[1]
    return dict(paidSHA256=science["paidArchiveSHA256"],certificate=projections[0],checks=archives)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = audit()
    text = json.dumps(data,indent=2)+"\n"
    path = HERE/"certificate.json"
    if args.write:
        path.write_text(text)
    else:
        assert text == path.read_text()
    print("38/38 sites nonzero in ten independent parities; two readers, ten arms, two openings.")
