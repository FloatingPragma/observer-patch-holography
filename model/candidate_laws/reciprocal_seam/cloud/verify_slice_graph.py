"""Check every native Level 202 gateway, sharp electric budget and shared cut record."""
import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from .. import RELEASE
from .reader_index import write_json

CHUNK = 131_072
EXTERIOR = 2**32-1
ABSENT = -128
ARRAYS = {"keys.u64":("<u8",1),"core-mask.u8":("u1",1),"neighbors.u32":("<u4",3),
          "reverse.u8":("u1",3),"ports.u8":("u1",3),"rows.u8":("u1",48),"electric.i8":("i1",8)}


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def require(condition,name):
    if not np.all(condition):
        raise ValueError(name)


class Slice:
    def __init__(self,folder):
        self.folder = Path(folder)
        self.geometry = read(self.folder/"geometry.json")
        self.electric = read(self.folder/"electric-summary.json")
        self.material = read(self.folder/"summary.json")
        self.size = self.geometry["owners"]
        if (self.geometry["level"] != 202 or self.electric["release"] != RELEASE
                or self.size != self.electric["owners"] or self.geometry["core"] != self.electric["reported_owners"]
                or self.material["owners_including_halo"] != self.size or self.material["reported_owners"] != self.geometry["core"]):
            raise ValueError("Unregistered Level 202 material, electric or geometry scope")
        self.arrays = {}
        self.hashes = {}
        for name,(dtype,width) in ARRAYS.items():
            path = self.folder/name
            shape = (self.size,) if width==1 else (self.size,width)
            if path.stat().st_size != self.size*width*np.dtype(dtype).itemsize:
                raise ValueError("Unexpected native array width "+name)
            self.arrays[name] = np.memmap(path,dtype=dtype,mode="r",shape=shape)
            self.hashes[name] = sha(path)
        for name,value in self.electric["input_sha256"].items():
            require(self.hashes[name]==value,"Sharp record input hash mismatch "+name)
        require(self.hashes["electric.i8"]==self.electric["electric_sha256"],"Sharp record digest differs")
        self.hashes["geometry.json"] = sha(self.folder/"geometry.json")
        self.hashes["electric-summary.json"] = sha(self.folder/"electric-summary.json")
        self.hashes["summary.json"] = sha(self.folder/"summary.json")

    def __getitem__(self,name):
        return self.arrays[name]


def verify(directory):
    data=Slice(directory)
    keys,mask=data["keys.u64"],data["core-mask.u8"]
    graph,reverse,ports=data["neighbors.u32"],data["reverse.u8"],data["ports.u8"]
    stock,flux=data["rows.u8"],data["electric.i8"]
    center=data.geometry["center_index"]
    base=int(data.geometry["address_base"])
    require(base+int(keys[center])==int(data.geometry["center"]) and mask[center]==1,"Native center/address map differs")
    totals=Counter()
    for start in range(0,data.size,CHUNK):
        stop=min(data.size,start+CHUNK)
        indices=np.arange(start,stop,dtype="<u4")
        block=slice(start,stop)
        k,core,g,t,p,r,e=keys[block],mask[block],graph[block],reverse[block],ports[block],stock[block],flux[block]
        require(np.all(k[1:]>k[:-1]) and (not start or k[0]>keys[start-1]),"Native addresses must strictly increase")
        require((core==0)|(core==1),"Nonbinary reporting membership")
        require((r[core==1,47]==1),"Uncertified reporting material")
        require((t<3)&(p<12),"Invalid reciprocal slot or native port")
        require((p[:,0]!=p[:,1])&(p[:,1]!=p[:,2])&(p[:,0]!=p[:,2]),"Duplicate native ports")
        for a,b in ((0,1),(1,2),(0,2)):
            require((g[:,a]==EXTERIOR)|(g[:,b]==EXTERIOR)|(g[:,a]!=g[:,b]),"Duplicate present peer")
        is_core=core.astype(bool)
        missing=g==EXTERIOR
        require(~np.any(missing[is_core]),"Reporting station has an exterior stub")
        totals["reporting_owners"]+=int(core.sum())
        totals["halo_owners_with_exterior_stubs"]+=int(np.any(missing,axis=1).sum())
        recorded=e[:,:3].astype("i2")
        require(np.where(recorded==ABSENT,0,recorded).sum(axis=1)==e[:,6].astype("i2")-e[:,5],"Owner primary Gauss comparison differs")
        totals["owner_charge_budgets"]+=len(k)
        counts=np.bincount(missing.sum(axis=1),minlength=4)
        for n,count in enumerate(counts):
            totals[f"owners_with_{n}_exterior_stubs"]+=int(count)
        for slot in range(3):
            peers=g[:,slot]; absent=peers==EXTERIOR; present=~absent
            tag=r[:,4+slot]; enrolled=(r[:,7]>>slot)&1
            require((tag[absent]==255)&(e[absent,slot]==ABSENT),"Exterior seam has a native comparison")
            totals["exterior_halo_stubs"]+=int(absent.sum())
            other=peers[present]; back=t[present,slot]; idx=indices[present]
            require((other<data.size)&(other!=idx),"Present neighbor outside the chart or a self reference")
            require((graph[other,back]==idx)&(reverse[other,back]==slot),"Reciprocal neighbor and slot disagree")
            home_tag=tag[present]; other_tag=stock[other,4+back]; status=home_tag>>4
            require(((other_tag>>4)==status)&((home_tag&3)==((other_tag>>2)&3))&
                    (((home_tag>>2)&3)==(other_tag&3)),"Shared material comparison disagrees")
            mutually_enrolled=(enrolled[present]!=0)&(((stock[other,7]>>back)&1)!=0)
            require(((status==0)|(status==1)|(status==3))&(mutually_enrolled==(status!=3)),"Enrollment or decision differs")
            local=e[present,slot].astype("i2"); peer_flux=flux[other,back].astype("i2")
            require((local==ABSENT)==(status==3),"Missing flux on a completed seam or a flux on an abstention")
            require((peer_flux==ABSENT)==(status==3),"Opposite station disagrees about availability")
            booked_seam=status!=3
            require(local[booked_seam]+peer_flux[booked_seam]==0,"Outward electric readings disagree")
            require(local[status==0]==0,"Quiet repair changed flux")
            unique=idx<other
            lhs_core=core[present];rhs_core=mask[other]
            totals["present_peer_ends"]+=len(other)
            totals["undirected_present_seams"]+=int(unique.sum())
            totals["core_core_seams"]+=int(np.count_nonzero(unique&(lhs_core==1)&(rhs_core==1)))
            totals["core_halo_seams"]+=int(np.count_nonzero(unique&(lhs_core!=rhs_core)))
            totals["halo_halo_seams"]+=int(np.count_nonzero(unique&(lhs_core==0)&(rhs_core==0)))
            for code,label in ((0,"quiet"),(1,"strict"),(3,"abstained")):
                totals[label+"_seams"]+=int(np.count_nonzero(unique&(status==code)))
            totals["nonzero_strict_seams"]+=int(np.count_nonzero(unique&(status==1)&(local!=0)))
        admitted=e[:,7]!=ABSENT
        require((e[~admitted,3]==ABSENT)&(e[~admitted,4]==ABSENT),"Unbooked owner has an exchange record")
        selected=e[admitted,7].astype(int)
        require((selected>=0)&(selected<3),"Invalid booked slot")
        ii=np.flatnonzero(admitted); j=g[ii,selected]; back=t[ii,selected]
        require(j<data.size,"Booking points outside the geometry")
        a=e[ii].astype("i2"); b=flux[j].astype("i2"); original=a[np.arange(len(ii)),selected]
        require((b[:,7]==back)&(original!=ABSENT)&(b[np.arange(len(ii)),back]==-original),"Booked endpoints differ")
        require((a[:,3]==original+b[:,6]-a[:,6])&(a[:,3]==-b[:,3])&
                (a[:,4]==original)&(a[:,4]==-b[:,4]),"Forward or inverse booked electric budget differs")
        unique=indices[ii]<j
        totals["booked_swaps"]+=int(unique.sum())
        totals["nonzero_booked_transfers"]+=int(np.count_nonzero(unique&(a[:,3]!=a[:,4])))
    totals["buffered_owners"]=data.size
    require(totals["reporting_owners"]==data.geometry["core"],"Reporting membership denominator differs")
    require(3*data.size==totals["present_peer_ends"]+totals["exterior_halo_stubs"],"Unaccounted native gateways")
    require(2*totals["undirected_present_seams"]==totals["present_peer_ends"],"Unpaired native graph")
    for label,count in data.electric["counts"].items():
        require(totals[label]==count,"Fresh full-graph count disagrees with acquisition: "+label)
    return {"schema":"oph.reciprocal-seam.complete-gateway-audit.v1","release":RELEASE,
            "seed":data.electric["seed"],"core_radius":data.geometry["core_radius"],"halo_rings":data.geometry["halo_rings"],
            "first_native_address":str(base+int(keys[0])),"last_native_address":str(base+int(keys[-1])),
            "reader_sha256":sha(Path(__file__)),"native_inputs_sha256":data.hashes,"counts":dict(totals)}


def overlap(first,second):
    old,new=Slice(first),Slice(second)
    base=int(old.geometry["address_base"])
    if (base!=int(new.geometry["address_base"]) or old.geometry["center"]!=new.geometry["center"]
            or old.electric["seed"]!=new.electric["seed"] or old.electric["shot"]!=new.electric["shot"]
            or old.geometry["core_radius"]>=new.geometry["core_radius"]):
        raise ValueError("Cuts differ in native center, relative-address calibration, shot, seed or radius ordering")
    keys,bigger=old["keys.u64"],new["keys.u64"]
    totals=Counter()
    for start in range(0,old.size,CHUNK):
        stop=min(start+CHUNK,old.size);section=slice(start,stop)
        registered=keys[section]; at=np.searchsorted(bigger,registered)
        require(np.all(at<new.size) and np.array_equal(bigger[at],registered),"An earlier native address disappeared")
        require(old["ports.u8"][section]==new["ports.u8"][at],"Earlier slot-ordered native mouths differ")
        require(old["reverse.u8"][section]==new["reverse.u8"][at],"Earlier reciprocal slot labels differ")
        small_mask=old["core-mask.u8"][section]==1
        require(new["core-mask.u8"][at[small_mask]]==1,"An earlier reporting station left the larger core")
        require(old["rows.u8"][section][small_mask]==new["rows.u8"][at[small_mask]],"Earlier complete reporting material row differs")
        require(old["electric.i8"][section][small_mask]==new["electric.i8"][at[small_mask]],"Earlier signed electric and inverse record differs")
        totals["matched_addresses_and_slot_triples"]+=len(at)
        totals["matched_reporting_material_and_electric_rows"]+=int(small_mask.sum())
        for slot in range(3):
            peers=old["neighbors.u32"][section,slot]; observed=peers!=EXTERIOR
            target=new["neighbors.u32"][at,slot]
            require(np.all(target[observed]<new.size) and np.array_equal(keys[peers[observed]],bigger[target[observed]]),"Earlier peer's absolute native address changed")
            totals["matched_present_slot_peer_addresses"]+=int(observed.sum())
            totals["earlier_outer_stubs_resolved"]+=int(np.count_nonzero(~observed&(target!=EXTERIOR)))
    return {"schema":"oph.reciprocal-seam.nested-gateway-audit.v1","release":RELEASE,"seed":old.electric["seed"],
            "earlier_core_radius":old.geometry["core_radius"],"larger_core_radius":new.geometry["core_radius"],
            "earlier_inputs_sha256":old.hashes,"larger_inputs_sha256":new.hashes,"reader_sha256":sha(Path(__file__)),
            "comparisons":dict(totals)}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--larger",type=Path)
    args=cli.parse_args()
    result=overlap(args.material,args.larger) if args.larger else verify(args.material)
    write_json(args.output,result)
    print(json.dumps(result.get("counts",result.get("comparisons",{}))),flush=True)
