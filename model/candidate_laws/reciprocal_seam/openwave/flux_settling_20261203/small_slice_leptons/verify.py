"""Independently count the occupied faces by walking backwards from every persistent strict mouth."""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def verify(native,receipt):
    census=json.loads(receipt.read_bytes())
    n=census["buffered_owners"]
    arrays={}
    for file,t,w in (("rows.u8","u1",48),("electric.i8","i1",8),("neighbors.u32","<u4",3),
                     ("reverse.u8","u1",3),("core-mask.u8","u1",1)):
        assert digest(native/file)==census["source_hashes"][file]
        arrays[file]=np.memmap(native/file,mode="r",dtype=t,shape=(n,w) if w>1 else n)
    rows,field,graph,reverse,core=arrays.values()
    mask=Counter(); curls=Counter(); electric=Counter()
    for start in range(0,n,131072):
        stop=min(start+131072,n)
        seed=start+np.flatnonzero((core[start:stop]!=0)&(rows[start:stop,2]==2))
        lead=rows[seed,3].astype(np.intp)
        assert np.all(rows[seed,4+lead]>>4==1)
        a=seed.copy();s=lead.copy(); active=np.ones(len(seed),bool)
        spots=np.zeros(len(seed),np.uint8)
        collars=np.zeros(len(seed),np.int16);fields=np.zeros(len(seed),np.int16)
        field_read=np.ones(len(seed),bool)
        for step in range(6):
            slot=(s+2)%3
            peer=graph[a,slot].astype(np.intp)
            present=(peer<n)
            peer[~present]=a[~present]
            port=np.where(present,reverse[a,slot],0).astype(np.intp)
            active &= present & (core[peer]!=0)
            # This is the preceding forward-oriented step, seen from the other end.
            record=rows[peer,4+port];strict=record>>4==1
            spots |= strict.astype(np.uint8)<<step
            collars += np.where(strict,(record&3).astype(np.int16)-1,0)
            flux=field[peer,port].astype(np.int16);fields+=np.where(flux==-128,0,flux);field_read&=flux!=-128
            a,s=peer,port
            close=active & (a==seed) & (s==lead)
            if not close.any():
                continue
            for pattern,k in zip(*np.unique(spots[close],return_counts=True)):
                marks=int(pattern).bit_count()
                mask[(step+1,marks)] += int(k)
                if marks==3:
                    assert step==5 and pattern in (0b101010,0b010101)
            yes=close & np.isin(spots,(0b101010,0b010101)) if step==5 else np.zeros(len(seed),bool)
            for value,k in zip(*np.unique(collars[yes],return_counts=True)):curls[str(int(value))]+=int(k)
            for value,k in zip(*np.unique(fields[yes&field_read],return_counts=True)):electric[str(int(value))]+=int(k)
            electric["unread"]+=int((yes&~field_read).sum())
            active&=~close
    assert all(value % marks == 0 for (length,marks),value in mask.items())
    occupied={f"{length} sides, {marks} strict":value//marks for (length,marks),value in mask.items()}
    assert occupied=={k:v for k,v in census["faces"]["marked_seams_by_face"].items() if not k.endswith("0 strict")}
    for actual,expected in ((curls,"three_mark_collar_sum"),(electric,"three_mark_electric_circulation_thirds")):
        assert all(n%3==0 for n in actual.values())
        assert {k:v//3 for k,v in actual.items()}==census["faces"][expected]
    return dict(run=census["run"],census_sha256=digest(receipt),independent_reader_sha256=digest(Path(__file__)),
                occupied_faces_exactly_match=True,three_mark_primary_flux_census_matches=True,
                independently_read_three_marked_faces=sum(curls.values())//3,all_three_occurrences_read=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("native",type=Path);p.add_argument("census",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();a.output.write_text(json.dumps(verify(a.native,a.census),indent=2)+"\n")
