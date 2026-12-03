"""Serialize each archived three-port row and certify its screen displacement and reciprocal slot."""
import argparse
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..formation_work import ranks
from ..inverse_catalogue import material
from .replay import HERE, DEPTH
from .screen_geometry import screen_coordinates
from .transport_topology import reporting_mask

# Rectangular tiling of the integer centroid chart. Each 3x3 square contains
# two opposite native triangle centers. Missing squares are explicitly empty.
SIDE = 64
WIDTH = 3*SIDE
CELLS = 2*SIDE*SIDE
PLANES = 9
AVAILABLE = 128
REPORTING = 64
BATCH = 196608
PARENT = HERE.parents[7]


def require(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def board_tiles(board, cache, dest):
    graph,rows,keys=material(cache,board,hashes:={})
    core=reporting_mask(board,cache,graph,hashes)
    count=len(keys)
    x=np.empty(count,np.int32)
    y=np.empty(count,np.int32)
    # The 6 possible planar displacements depend on triangle orientation.
    # Use the archived slot-specific peer decision to certify each displacement.
    for i in range(0,count,BATCH):
        j=min(count,i+BATCH)
        geom=screen_coordinates(board,keys[i:j])
        x[i:j],y[i:j]=geom[:,0],geom[:,1]
        require((x[i:j]%3==y[i:j]%3)&(x[i:j]%3!=0),"Unknown native centroid orientation")
    tile=np.empty(count,np.int32)
    indices=np.empty(count,np.int16)
    values=np.zeros((PLANES,count),dtype=np.uint8)
    exterior={}
    summary=Counter()
    for i in range(0,count,BATCH):
        j=min(count,i+BATCH); idx=np.arange(i,j)
        gx,gy=x[i:j],y[i:j]
        s=np.where(gx%3==1,1,-1)
        rec=rows[i:j]
        enrolled=rec[:,7]
        require((enrolled<8)&(rec[:,0]<=2)&(rec[:,1]<=2),"Unexpected enrolled mask or load")
        values[0,i:j]=AVAILABLE + core[i:j].astype(np.uint8)*REPORTING + enrolled
        values[1,i:j]=rec[:,0]+(rec[:,1]<<2)
        depth=ranks(rec)
        require((depth<255)|(depth==65535),"Service depth exceeds published encoding")
        values[3:6,i:j]=np.where(depth==65535,255,depth).T
        values[6:9,i:j]=rec[:,4:7].T
        tile[i:j]=(gx//WIDTH)*2048+(gy//WIDTH)
        indices[i:j]=(((gy%WIDTH)//3)*SIDE+(gx%WIDTH)//3)*2+(gx%3-1)
        direction_code=np.zeros(j-i,np.uint8)
        for slot in range(3):
            peer=graph[i:j,slot]
            ok=peer<count
            summary["internal_directed_ports"]+=int(np.count_nonzero(ok))
            summary["exterior_directed_ports"]+=int(np.count_nonzero(~ok))
            require(ok|(~core[i:j].astype(bool)),"Reporting source has unobserved peer")
            if np.any(~ok) and board=="l13":
                for key,p in zip(keys[i:j][~ok],peer[~ok],strict=True):
                    if int(p)<2**32-1:
                        exterior[str(int(key)*3+slot)]=int(p)
            origins=idx[ok]; neighbors=peer[ok]
            back_match=graph[neighbors]==origins[:,None]
            require(back_match.sum(axis=1)==1,"Peer does not reciprocate the native slot")
            back=back_match.argmax(axis=1)
            rx=(x[neighbors]-gx[ok])*s[ok]
            ry=(y[neighbors]-gy[ok])*s[ok]
            require(((rx==1)&(ry==1))|((rx==-2)&(ry==1))|((rx==1)&(ry==-2)),
                    "Native gateway endpoints do not share one planar triangle edge")
            direction=np.full(j-i,3,dtype=np.uint8)
            direction[ok]=np.where(rx==-2,1,np.where(ry==-2,2,0))
            direction_code |= direction << (slot*2)
            mutual=((enrolled[ok]>>slot)&1).astype(bool)&((rows[neighbors,7]>>back)&1).astype(bool)
            primary_depth=depth[ok,slot]
            reciprocal_depth=rows[neighbors,8+2*back].astype(int)+256*rows[neighbors,9+2*back].astype(int)
            require(primary_depth==reciprocal_depth,"Bilateral service rank disagrees")
            require((primary_depth>0)&(primary_depth<65535)==mutual,
                    "Mutual enrollment does not agree with the serviced gateway")
            a_code=rec[ok,4+slot]; b_code=rows[neighbors,4+back]
            require((a_code>>4==b_code>>4) &
                    ((a_code&3)==((b_code>>2)&3)) & (((a_code>>2)&3)==(b_code&3)),
                    "Directed service receipts disagree")
            summary["mutual_directed_ports"]+=int(mutual.sum())
            summary["core_core_directed_ports"]+=int((core[origins].astype(bool)&core[neighbors].astype(bool)).sum())
        values[2,i:j]=direction_code
    order=np.argsort(tile,kind="stable")
    tile_ids,starts=np.unique(tile[order],return_index=True)
    end=np.r_[starts[1:],count]
    directory=dest/board
    directory.mkdir(parents=True,exist_ok=True)
    tile_index={}
    for identifier,start,stop in zip(tile_ids,starts,end,strict=True):
        ids=order[start:stop]; pos=indices[ids]
        require(len(np.unique(pos))==len(pos),"Two native stations map to one tensor cell")
        planes=np.zeros((PLANES,CELLS),np.uint8)
        planes[:,pos]=values[:,ids]
        tx,ty=divmod(int(identifier),2048)
        raw=planes.tobytes()
        packed=gzip.compress(raw,compresslevel=6,mtime=0)
        h=sha256(packed).hexdigest(); file=f"{tx}_{ty}-{h[:12]}.bin.gz"
        (directory/file).write_bytes(packed)
        tile_index[f"{tx},{ty}"]=[file,int(len(pos)),len(packed),h,sha256(raw).hexdigest()]
    summary.update(archived_stations=count,reporting_stations=int(np.count_nonzero(core)),
                   halo_stations=count-int(np.count_nonzero(core)),populated_tiles=len(tile_index))
    require(summary["internal_directed_ports"]+summary["exterior_directed_ports"]==3*count,"Missing gateway rows")
    print(board,dict(summary),flush=True)
    return {"depth":DEPTH[board],"denominator":3<<DEPTH[board],"summary":dict(summary),
            "bounds":{"min_x":int(x.min()),"max_x":int(x.max()),"min_y":int(y.min()),"max_y":int(y.max())},
            "exterior_offsets":exterior,"tiles":tile_index,"input_sha256":hashes}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--l13-cache",type=Path,required=True)
    parser.add_argument("--l202-cache",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=PARENT/"experiment-atlas/LSS/data/native-wiring")
    args=parser.parse_args()
    manifest={"version":1,"tile_width":WIDTH,"cells_per_side":SIDE,"bytes_per_cell":PLANES,
              "encoding":"Planar uint8 arrays: coverage/enrollment, loads, observed directional permutation per port, ranks at slots 0..2, directed service receipt bytes at slots 0..2. Coverage distinguishes empty, reporting and exterior-buffer stations.",
              "boards":{},"producer_sha256":sha256(Path(__file__).read_bytes()).hexdigest()}
    for board,cache in (("l13",args.l13_cache),("l202",args.l202_cache)):
        manifest["boards"][board]=board_tiles(board,cache,args.output)
    with TemporaryDirectory(dir=args.output) as work:
        file=Path(work)/"manifest.json"
        file.write_text(json.dumps(manifest,separators=(",",":")))
        file.replace(args.output/"manifest.json")


if __name__=='__main__':
    main()
