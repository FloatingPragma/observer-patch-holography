"""Compare copied electric-meter readings to two endpoint contours and their local enlargements."""
import argparse
from collections import Counter
from hashlib import sha256
import math
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_09.witnessed_pair import read_inputs, require
from model.candidate_laws.reciprocal_seam.openwave.row_12.relative_charge import check_file, native_weights
from model.candidate_laws.reciprocal_seam.observer_tests.scalar.search import response_tables
from model.candidate_laws.reciprocal_seam_history.openwave.row_01.charge_contours import contour
from model.experiments.joined_seam.replay import charged_write, VACANT, DOUBLE, WEAK_UP, WEAK_DOWN

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
PANELS = ("all", "same_nonzero", "same_nonzero_rigid", "both_zero_rigid")


def face(rows, graph, reverse, core, start, initial):
    """Return the oriented reciprocal readings around each certified elementary face."""
    home, slot = start.copy(), initial.copy()
    complete = core[start].copy()
    closed = np.zeros(len(home), dtype=bool)
    total = np.zeros(len(home), dtype=int)
    edges = []
    for _ in range(6):
        active = complete & ~closed
        peer = graph[home, slot].copy()
        complete &= ~active | (peer < len(core))
        peer[~complete] = home[~complete]
        complete &= ~active | core[peer]
        active &= complete
        back = reverse[home, slot].copy()
        require(np.all(back[active] < 3), "Missing reciprocal slot")
        back[~active] = 0
        require(np.all(graph[peer[active],back[active]] == home[active]), "Nonreciprocal walk")
        head, tail = rows[home,4+slot], rows[peer,4+back]
        require(np.all(tail[active] == ((head[active]&240) | ((head[active]&3)<<2)
                                        | ((head[active]>>2)&3))), "Seam records disagree")
        delta = np.where(active & (head>>4 == 1), ((head&3).astype(int) - ((head>>2)&3))//2, 0)
        total += delta
        edges.append((home,peer,back,delta,active.copy()))
        home = np.where(active,peer,home)
        slot = np.where(active,(back+1)%3,slot)
        closed |= active & (home==start) & (slot==initial)
    require(np.all(~complete | closed), "Elementary face failed to close")
    return total,complete,edges


def enclosing(rows,graph,reverse,core,centers):
    """Walk the boundary of the three-face star and attach each exterior face once per shared edge."""
    covered = np.ones(len(centers),bool)
    stable = covered.copy()
    base = np.zeros(len(centers),int)
    direct = base.copy()
    for slot in range(3):
        inner,ok,edges = face(rows,graph,reverse,core,centers,np.full(len(centers),slot))
        covered &= ok
        base += inner
        for home,peer,back,delta,active in edges:
            outer = active & (home!=centers) & (peer!=centers)
            if not np.any(outer):
                continue
            direct[outer] += delta[outer]
            ext, valid, _ = face(rows,graph,reverse,core,peer[outer],back[outer])
            covered[outer] &= valid
            stable[outer] &= ext == 0
    require(np.all(base[covered]==direct[covered]), "Star does not agree with directly read perimeter")
    return base,stable,covered


def direct_ratio(counts, weights):
    """One direct colour blade and the independently read weak calibration gap."""
    n,k = counts.reshape(2,12,2,4)
    included = n[:,:,2:]
    if np.any(included == 0):
        return {"weak_unit_resolved":False}
    rates = k[:,:,2:] / included
    slope = weights @ (rates[:,0,:]-rates[:,1,:])
    v = np.sum(weights[:,None,None]**2/included, axis=(0,1))
    # Two statements (unit and ratio) for each of 24 archived carrier/panel
    # combinations and four new fixed-booking experiments: 56 statements.
    budget = math.log(2*56/.05)/2
    delta,unit = map(float,slope)
    radius = math.sqrt(budget*v[1])
    if unit <= radius:
        return {"weak_unit_resolved":False,"weak_unit_interval":[unit-radius,unit+radius]}
    a = unit**2-budget*v[1]
    root = math.sqrt((delta*unit)**2-a*(delta**2-budget*v[0]))
    return {"weak_unit_resolved":True,"weak_unit_interval":[unit-radius,unit+radius],
            "direct_colour_relative_to_weak":{"estimate":round(delta/unit,7),"simultaneous_95_interval":
                [round((delta*unit-root)/a,7),round((delta*unit+root)/a,7)]}}


def rim_witness(arrays,center):
    rows,g,rev=(arrays[k] for k in ("rows.u8","neighbors.u32","reverse.u8"))
    core=arrays.get("core-mask.u8",np.ones(len(rows),bool))
    def outer_boundary(faces):
        edges={}
        for f in faces:
            for a,b,value in f:
                if (b,a) in edges:
                    require(edges.pop((b,a))==-value,"Opposite seam signs disagree")
                else:
                    require((a,b) not in edges,"Overlapping face orientation")
                    edges[a,b]=value
        following={a:b for a,b in edges}
        require(len(following)==len(edges)==len(set(following.values())),"Boundary is not a simple circuit")
        start=min(following); node=start; ordered=[]
        while len(ordered)<len(edges):
            nxt=following[node]
            ordered.append((node,nxt,edges[node,nxt]));node=nxt
            if node==start:break
        require(len(ordered)==len(edges) and node==start,"Multiple boundary components")
        return ordered
    faces=[contour(g,rev,rows,core,int(center),i) for i in range(3)]
    border=outer_boundary(faces)
    additions={}
    for a,b,_ in border:
        s=int(np.flatnonzero(g[b]==a).item())
        adjacent=contour(g,rev,rows,core,b,s)
        label=tuple(sorted(x for x,_,_ in adjacent))
        if label not in additions:
            extension=outer_boundary([*faces,adjacent])
            additions[label]=sum(z for _,_,z in extension)
    return {"oriented_perimeter_buffer_indices_and_increments":[[int(a),int(b),int(x)] for a,b,x in border],
            "base":sum(x for _,_,x in border),"one_face_enlargements":list(additions.values())}


def replay_fixed(arrays,chosen,chart_map,weights,tables,level):
    selected=chosen.get("marked")
    if selected is None or selected[2] not in chosen["quiet"]:
        return {}
    quiet=chosen["quiet"][selected[2]]
    marked_weak=chosen.get("weak")
    _,held,_=tables
    rng=np.random.default_rng(2026120205+level)
    repeat=65536
    samples={}
    for name,booking in (("matching_nonzero",selected),("matching_zero",quiet)):
        home, dest, chart=booking
        word=np.argsort(chart_map[chart])
        trials=1+2*word[:,None]+np.array([0,1])[None,:]
        probability=held[chart,trials,:4,1]
        n=np.full(probability.shape,repeat)
        plus=rng.binomial(n,probability)
        result=direct_ratio(np.stack((n,plus)),weights)
        rims=[rim_witness(arrays,o) for o in (home,dest)]
        require(rims[0]["base"]==rims[1]["base"] and
                all(v==r["base"] for r in rims for v in r["one_face_enlargements"]), "Contour mismatch")
        closure=lambda r: {tuple(sorted((a,b))) for a,b,z in r["oriented_perimeter_buffer_indices_and_increments"] if z}
        common=closure(rims[0])&closure(rims[1])
        offsets=arrays.get("keys.u64")
        samples[name]={"buffer_indices":[home,dest], "native_address_offsets":
            [int(i if offsets is None else offsets[i]) for i in (home,dest)],"signed_chart":chart,"rims":rims,
            "common_unsigned_marked_perimeter_edges":len(common),"repetitions_per_setting":repeat,
            "positive_counts":plus.tolist(),"charge_read":result}
    # The rank-three sector filter acts identically on every received single stock.
    # A held maximally entangled reference has reduced colour weight 3/5.
    # Strict birth amplitudes occupy only the two weak levels, and the native
    # signed rotations preserve the two blocks, so the colour probability is zero.
    for src in ((VACANT,DOUBLE),(DOUBLE,VACANT)):
        require(all(l in (WEAK_UP,WEAK_DOWN) and r in (WEAK_UP,WEAK_DOWN)
                    for _,_,l,r in charged_write(*src)), "Strict write reaches colour")
    if marked_weak:
        home,dest,chart=marked_weak
        offsets=arrays.get("keys.u64")
        samples["new_colour_sector_filter"]={"same_local_filter_trials_each":4096,
            "repaired_weak_source_and_receiver_offsets":[int(i if offsets is None else offsets[i]) for i in (home,dest)],
            "repaired_chart":chart, "weak_rims":[rim_witness(arrays,o) for o in (home,dest)],
            "observed_colour_clicks_repaired_weak":int(rng.binomial(4096,0)),
            "observed_colour_clicks_marked_held_reference":int(rng.binomial(4096,3/5)),
            "registered_input_colour_probabilities":[0,0.6]}
    return samples

def read_disk(arrays, chart_map, weights, tables, level, histories=None):
    rows,graph,reverse = (arrays[k] for k in ("rows.u8","neighbors.u32","reverse.u8"))
    core = arrays.get("core-mask.u8", np.ones(len(rows),bool)).astype(bool,copy=False)
    n = len(core)
    colours = {k:np.zeros((2,96),int) for k in PANELS}
    weak = {k:Counter() for k in PANELS}
    counts = Counter()
    witness = {}
    written = []
    chosen = {"quiet":{}}
    for start in range(0,n,1<<18):
        block = rows[start:start+(1<<18)]
        formed = (block[:,2]==2)&((block[:,34]&3)==2)
        held = (block[:,2]==1)&(block[:,30]<4)&(block[:,29]>=1)&(block[:,29]<=24)
        eligible = core[start:start+len(block)] & (block[:,22]==1) & (formed|held)
        owners = start+np.flatnonzero(eligible)
        for source in np.array_split(owners, (len(owners)+1023)//1024 or 1):
            if not len(source):
                continue
            r = rows[source]
            slot = r[:,23]
            target = graph[source,slot]
            valid = target < n
            valid[valid] &= core[target[valid]]
            is_weak = r[:,2]==2
            partner = graph[source,np.where(is_weak,r[:,3],slot)]
            valid &= partner<n
            valid[valid] &= core[partner[valid]]
            valid &= ~is_weak | (target!=partner)
            source,target,partner = source[valid],target[valid],partner[valid]
            r,slot,is_weak = r[valid],slot[valid],is_weak[valid]
            if not len(source):
                continue
            back = reverse[source,slot]
            require(np.all(graph[target,back]==source), "Booking is not reciprocal")
            copy = rows[target,37+back]
            raw = np.where(is_weak,r[:,35]&1,r[:,31])
            corrected = np.where(is_weak,r[:,36]&1,r[:,32])
            require(np.all(copy==np.where(is_weak,16,8)+2*raw+corrected), "Receiving meter mismatch")
            require(np.all(rows[partner[is_weak],45]==r[is_weak,34]//4) and
                    np.all(rows[partner[is_weak],46]==(r[is_weak,35]>>1)+(r[is_weak,36]&2)), "Partner mismatch")
            w0,s0,c0 = enclosing(rows,graph,reverse,core,source)
            w1,s1,c1 = enclosing(rows,graph,reverse,core,target)
            ok = c0&c1
            equal_nonzero = (w0==w1)&(w0!=0)
            populations = {"all":ok,"same_nonzero":ok&equal_nonzero,
                           "same_nonzero_rigid":ok&equal_nonzero&s0&s1,
                           "both_zero_rigid":ok&(w0==0)&(w1==0)&s0&s1}
            for ix in np.flatnonzero((populations["same_nonzero_rigid"]|populations["both_zero_rigid"])):
                site=(int(source[ix]),int(target[ix]),int(r[ix,24]))
                if is_weak[ix]:
                    if populations["same_nonzero_rigid"][ix]: chosen.setdefault("weak",site)
                elif populations["same_nonzero_rigid"][ix]:
                    chosen.setdefault("marked",site)
                else:
                    chosen["quiet"].setdefault(site[2],site)
            for label,selection in populations.items():
                colour_selection = selection & ~is_weak
                cmd = r[colour_selection,29]-1
                port = chart_map[r[colour_selection,24], cmd//2]
                ix = 8*port+4*(cmd%2)+r[colour_selection,30]
                colours[label][0] += np.bincount(ix,minlength=96)
                colours[label][1] += np.bincount(ix[(copy[colour_selection]&1)==1],minlength=96)
                for bit in (0,1):
                    weak[label][str(bit-1)] += int(np.sum(selection & is_weak & (corrected==bit)))
            counts["incomplete_two_endpoint_contours"] += int(np.sum(~ok))
            counts["formed_active_z_on_distinct_receiver"] += int(is_weak.sum())
            counts["signed_four_blade_held_code"] += int((~is_weak).sum())
            for k in np.flatnonzero(is_weak&ok):
                flags = (w0[k],w1[k],s0[k],s1[k],int(corrected[k])-1)
                key = ",".join(str(int(v)) for v in flags)
                counts["weak_contours:"+key] += 1
                if histories is not None:
                    word = int(histories[target[k],source[k]])
                    require(word!=65535 and ((word>>2)&3)==int(rows[source[k],0]), "Source report missing from history")
                    written.append(word>>4)
                category = "nonzero_rigid" if populations["same_nonzero_rigid"][k] else "zero_rigid" if populations["both_zero_rigid"][k] else None
                if category is not None and category+str(flags[-1]) not in witness:
                    address = arrays.get("keys.u64")
                    ids = [int(v if address is None else address[v]) for v in (source[k],target[k],partner[k])]
                    witness[category+str(flags[-1])] = {"source_receiver_partner_offsets":ids,
                        "launch_and_destination_circulations":list(map(int,flags[:2])),
                        "active_code_charge":flags[-1],"pulse_id":int(r[k,29]),
                        "receiver_copy":int(copy[k])}
    ratio = {}
    for k, counts_code in colours.items():
        amount = int(counts_code[0].sum())
        data = {"signed_copied_reads":amount,"filled_blade_sign_port_bins":int(np.sum(counts_code[0]>0))}
        data.update(direct_ratio(counts_code,weights))
        ratio[k] = data
    return {"counts":{k:v for k,v in sorted(counts.items()) if not k.startswith("weak_contours:")},
            "formed_endpoints_by_contour_and_charge":{k[14:]:v for k,v in sorted(counts.items()) if k.startswith("weak_contours:")},
            "formed_charge_by_panel":{k:dict(v) for k,v in weak.items()},"held_code_by_panel":ratio,
            "new_fixed_booking_replays":replay_fixed(arrays,chosen,chart_map,weights,tables,level),
            "formed_witnesses":witness,"small_sphere_acquired_source_report_versions":sorted(written)}


def run(large10,large202,calibrations,table_binary):
    tables=response_tables(table_binary)
    ident = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    check_file(calibrations/"manifest.json",ident["archived_manifest_sha256"])
    manifest = json.loads((calibrations/"manifest.json").read_text())
    table_hash = manifest["provenance"]["metadata_sha256"]["tables.json"]
    check_file(calibrations/"tables.json",table_hash)
    table = json.loads((calibrations/"tables.json").read_text())
    require(table["analyzers"][:4]==["00-11","11-22","22-33","33-44"],"Unregistered charge blades")
    require(table["trials"][1:25]==[[[p,s]] for p in range(12) for s in (1,-1)],"Unexpected pulse ordering")
    chart = np.argsort(np.array(table["chart_action_order"]),axis=1)
    weights = native_weights()[0]["Q"]
    result = {"law":"Reciprocal Seam v3","calibration_sha256":table_hash,"levels":{}}
    specs = json.loads((RUNS/"manifest.json").read_text())["runs"]
    for s in specs:
        level,seed=s["level"], s["seed"]
        path=RUNS/f"level{level}-seed{seed}.npz"
        check_file(path,s["archive_sha256"])
        with np.load(path) as data:
            arrays = {k:data[v] for k,v in (("rows.u8","primary_rows"),("neighbors.u32","neighbors"),("reverse.u8","reverse"))}
            pins = {"rows.u8":s["primary_rows_sha256"],**s["native_provenance"]["geometry_sha256"]}
            for k in arrays:
                require(sha256(arrays[k].tobytes()).hexdigest()==pins[k],k)
            hist=data["first_receipts"]
            out=read_disk(arrays,chart,weights,tables,level,hist)
        result["levels"][str(level)] = {**out,"input_hashes":{k:pins[k] for k in arrays},"archive_sha256":s["archive_sha256"]}
    for lvl,folder,reference in ((10,large10,"level10-observer0.json"),(202,large202,"level202-r3000/level202-central.json")):
        receipt=json.loads((RUNS/reference).read_text())
        arrays,pins=read_inputs(folder,receipt)
        result["levels"][str(lvl)]={**read_disk(arrays,chart,weights,tables,lvl),"input_hashes":pins,
                                   "native_key_base":str(receipt["key_offset_base"])}
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level10",type=Path)
    parser.add_argument("level202",type=Path)
    parser.add_argument("level13_calibration",type=Path)
    parser.add_argument("detector_table",type=Path)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    record=run(args.level10,args.level202,args.level13_calibration,args.detector_table)
    if args.verify:
        require(json.loads(json.dumps(record))==json.loads((HERE/"results.json").read_text()),"Recomputed result differs")
    else:
        print(json.dumps(record,indent=2))
