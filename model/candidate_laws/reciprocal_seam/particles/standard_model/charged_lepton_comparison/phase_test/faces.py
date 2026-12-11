"""Reconstruct the first three prompt-loop comparisons on the archived marked faces."""
import argparse
from collections import Counter, deque
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ..face import CATALOGUE, CENSUS, MANIFEST, RUN, Native, digest

H = F(1, 3)


class OutsideCore(Exception):
    """The records do not certify the whole dependency region."""


class ForeignComponent(Exception):
    """A complete, disconnected enrolled component enclosed by the source chart."""


class LocalChart:
    """Area-weighted enrolled faces in the measured neighbourhood of one source."""

    def __init__(self, native, foreign=frozenset()):
        self.n = native
        self.foreign = foreign
        self.raw = {}
        self.merged = {}
        self.corners = {}
        self.boundaries = {}
        self.curl = {}
        self.columns = {}

    def across(self, dart):
        a, s = dart
        b, t = int(self.n.graph[a, s]), int(self.n.back[a, s])
        if b >= self.n.size or not self.n.core[b] or not self.n.core[a]:
            raise OutsideCore
        assert t < 3 and self.n.graph[b, t] == a and self.n.back[b, t] == s
        e = int(self.n.electric[a, s])
        peer = int(self.n.electric[b, t])
        assert (e == peer == -128) or (e != -128 and peer == -e)
        return (b, t), -128 if a in self.foreign or b in self.foreign else e

    def native_face(self, dart):
        if dart in self.raw:
            return self.raw[dart]
        trail = []
        d = dart
        while d not in trail:
            trail.append(d)
            (b, t), _ = self.across(d)
            d = (b, (t+1) % 3)
            assert len(trail) <= 6
        assert d == dart and len(trail) in (5, 6)
        i = trail.index(min(trail))
        face = tuple(trail[i:] + trail[:i])
        for d in trail:
            self.raw[d] = face
        return face

    def region(self, dart):
        first = self.native_face(dart)
        if first in self.merged:
            return self.merged[first]
        seen = {first}
        pending = [first]
        boundary = []
        while pending:
            for d in pending.pop():
                back, e = self.across(d)
                if e != -128:
                    boundary.append(d)
                    continue
                other = self.native_face(back)
                if other not in seen:
                    seen.add(other)
                    pending.append(other)
        key = min(face[0] for face in seen)
        for face in seen:
            self.merged[face] = key
        self.corners[key] = sum(map(len, seen))
        self.boundaries[key] = tuple(boundary)
        self.curl[key] = sum(int(self.n.electric[d]) for d in boundary)
        return key

    def neighbours(self, face):
        if face not in self.columns:
            others = [self.region(self.across(d)[0]) for d in self.boundaries[face]]
            self.columns[face] = Counter(other for other in others if other != face)
        return self.columns[face]

    def verify_enrollment(self, source):
        # An enrolled loop belonging to a disconnected component would change the merged
        # face chart. Certify every boundary endpoint by an actual enrolled path to source.
        want = {a for boundary in self.boundaries.values() for a, _ in boundary}
        seen = {source}
        todo = deque([(source, 0)])
        want.discard(source)
        while want and todo:
            a, depth = todo.popleft()
            if depth == 48:
                continue
            for s in range(3):
                if int(self.n.electric[a, s]) == -128:
                    continue
                try:
                    (b, _), _ = self.across((a, s))
                except OutsideCore:
                    continue
                if b not in seen:
                    seen.add(b)
                    want.discard(b)
                    todo.append((b, depth+1))
        if want:
            # Trace each apparently disconnected island to its own frontier.
            # If that queue empties, every enrolled exit has been checked. The
            # source observer's chart then merges BOTH sides of its foreign seams.
            foreign=set()
            for start in want:
                if start in foreign:
                    continue
                island={start}
                pending=[start]
                closed=True
                while pending and closed:
                    a=pending.pop()
                    for s in range(3):
                        if int(self.n.electric[a,s])==-128:
                            continue
                        try:
                            (b,_),e=self.across((a,s))
                        except OutsideCore:
                            closed=False
                            break
                        if e==-128:
                            continue
                        if b in seen or len(island)>512:
                            closed=False
                            break
                        if b not in island:
                            island.add(b)
                            pending.append(b)
                if closed:
                    foreign.update(island)
            if foreign:
                raise ForeignComponent(foreign)
            raise OutsideCore

    def evolution(self, face):
        # Phi(n+1) = 2 Phi(n) - Phi(n-1) - h² Cᵀ C A⁻¹ Phi(n).
        # Only two rings of neighbours can affect the third face reading.
        def advance(f, previous, older):
            b = previous[f] * 6 / self.corners[f]
            lap = sum(k*(b-previous[g]*6/self.corners[g]) for g, k in self.neighbours(f).items())
            return 2*previous[f] - older[f] - H*H*lap

        ring = {face, *self.neighbours(face)}
        two = ring.union(*(self.neighbours(f) for f in ring))
        p0 = dict.fromkeys(two, F())
        p1 = {f: -H*self.curl[f] for f in two}
        p2 = {f: advance(f, p1, p0) for f in ring}
        p3 = advance(face, p2, p1)
        self.verify_enrollment(face[0])
        # Independently step the seam and face meters in kick-then-drift order.
        def face_b(f, phi):
            return phi[f]*6/self.corners[f]

        def seam_after(d, phi, old):
            g = self.region(self.across(d)[0])
            f = self.region(d)
            return old + H*(face_b(f, phi)-face_b(g, phi))

        rim = self.boundaries[face]
        e1 = {d: seam_after(d, p1, int(self.n.electric[d])) for d in rim}
        e2 = {d: seam_after(d, p2, e1[d]) for d in rim}
        assert p1[face]-H*sum(e1.values()) == p2[face]
        assert p2[face]-H*sum(e2.values()) == p3
        return [F(), p1[face], p2[face], p3]

    def first_two(self, face):
        neighbours=self.neighbours(face)
        g=self.curl[face]
        assert self.corners[face]==6 and sum(neighbours.values())==6
        correction=sum(count*F(6*self.curl[n],self.corners[n]) for n,count in neighbours.items())
        self.verify_enrollment(face[0])
        return [F(),-H*g,-4*F(g,9)-correction/27,None]


def marked_faces(n, block=300_000):
    # A three-birth hexagon has a strict dart in each of its three alternating
    # positions. Starting on these darts also catches complete faces near a
    # catalogue footprint whose *other* edges fall outside the reporting core.
    found = {}
    for first in range(0,n.size,block):
        last=min(first+block,n.size)
        source=first+np.flatnonzero((n.rows[first:last,3]<3) & (n.core[first:last]!=0))
        a=source
        slot=n.rows[a,3].astype(np.intp)
        route=[]
        for step in range(6):
            b=n.graph[a,slot].astype(np.intp)
            t=n.back[a,slot].astype(np.intp)
            safe=b<n.size
            b[~safe]=0
            strict=(n.rows[a,4+slot]>>4)==1
            keep=safe & (t<3) & (n.core[b]!=0) & (strict==(step%2==0))
            route=[(r[keep],s[keep]) for r,s in route]
            route.append((a[keep],slot[keep]))
            a,slot=b[keep],(t[keep]+1)%3
        closed=(a==route[0][0]) & (slot==route[0][1])
        for ix in np.flatnonzero(closed):
            darts=[(int(r[ix]),int(s[ix])) for r,s in route]
            key=min(3*int(n.key[r])+s for r,s in darts)
            owners={r for r,_ in darts}
            assert len(owners)==6 and found.setdefault(key,owners)==owners
    return sorted(found.items(),key=lambda item:min(item[1]))


def on_source_component(n, dart, order):
    foreign=set()
    while True:
        chart=LocalChart(n,foreign)
        face=chart.region(dart)
        try:
            flux=chart.evolution(face) if order==3 else chart.first_two(face)
            return chart,face,flux
        except ForeignComponent as error:
            (island,)=error.args
            assert island and not island & foreign
            foreign.update(island)


def measure(observations):
    run = observations / RUN
    folder = observations / "audits" / (RUN+"-defect-catalogue")
    catalogue_file = folder / "catalogue/catalogue.json"
    census_file = folder / "assays" / (RUN+".json")
    assert [digest(p) for p in (run/"manifest.json", catalogue_file, census_file)] == [MANIFEST, CATALOGUE, CENSUS]
    catalogue = json.loads(catalogue_file.read_bytes())
    census = json.loads(census_file.read_bytes())["faces"]
    n = Native(run/"material", run/"manifest.json", catalogue["source_hashes"])
    counts = Counter()
    measurements, incomplete = [], []
    for face_id, rows in marked_faces(n):
        if not all(n.core[r] for r in rows):
            continue
        offset, slot = divmod(face_id, 3)
        matching = [row for row in rows if n.key[row] == offset]
        if not matching:
            continue
        chart = LocalChart(n)
        d = (matching[0], slot)
        raw = chart.native_face(d)
        assert set(r for r, _ in raw) == rows
        if any(int(n.electric[edge]) == -128 for edge in raw):
            counts["unread"] += 1
            continue
        face = chart.region(d)
        g = chart.curl[face]
        counts[str(g)] += 1
        assert chart.corners[face] == 6
        marks = []
        for a,s in raw:
            if n.rows[a,4+s] >> 4 == 1:
                (b,_), _ = chart.across((a,s))
                tag, receipt = n.delivery(a,b)
                marks.append((int(n.key[a]), int(n.key[b]), tag,
                              int(receipt["receiver"])-n.base if receipt else None))
        assert len(marks) == 3
        try:
            chart,face,flux = on_source_component(n,d,3)
        except OutsideCore:
            incomplete.append(face_id)
            chart=LocalChart(n)
            face=chart.region(d)
            try:
                chart,face,flux=on_source_component(n,d,2)
            except OutsideCore:
                flux=[F(),-H*g,None,None]
        item = dict(face_id=face_id, primary_circulation_thirds=g, flux=[str(x) if x is not None else None for x in flux],
                    lower_z=any(m[2]=="lower_z" for m in marks))
        if chart.foreign:
            item["disconnected_owner_offsets"]=sorted(int(n.key[a]) for a in chart.foreign)
        if abs(g)==9 or face_id==census["examples"]["lower_z"]["face_id"]:
            item["sources"] = marks
            if flux[2] is not None:
                item["neighbours"] = sorted((count, chart.corners[k], chart.curl[k]) for k,count in chart.neighbours(face).items())
        measurements.append(item)
    assert counts == census["three_mark_electric_circulation_thirds"], (counts,census["three_mark_electric_circulation_thirds"])
    assert len({row["face_id"] for row in measurements}) == len(measurements)
    return dict(run=RUN, manifest_sha256=MANIFEST, census_sha256=CENSUS, catalogue_sha256=CATALOGUE,
                raw_circulation_counts=dict(counts), incomplete_neighbourhoods=sorted(incomplete),
                measurements=sorted(measurements,key=lambda row:row["face_id"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(measure(args.observations), separators=(",",":"))+"\n")
