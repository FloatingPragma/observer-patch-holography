"""Recover the two birth orientations selected by the native primary Book."""
import argparse
from contextlib import ExitStack
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
import mmap
from pathlib import Path
import struct
import subprocess
from tempfile import TemporaryDirectory

from ....electric import repair_terms
from ...row_19.late_collar_readout import ARCHIVE, MANIFESTS, RELEASE, fixture

HERE = Path(__file__).resolve().parent
KERNEL = HERE.parents[2] / "coupled"
TABLE_SHA = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
BOUNDARY_SHA = "9cceed1615df16993ec3b632e64040dcf1f35420dfbe9241aca5100e2efaa711"
WORDS = tuple(product((0,1),repeat=2))
WEIGHT = (1,5,1)
# The explicit correspondences to the two Books used by the Lean proof.
BOOK = {
    "ordinary": [(1597173418,1597173419),(1597173462,1597173463),(1597173417,1597173419),
                 (1597173422,1597173423),(1597173410,1597173422),(1597173417,1597173422)],
    "held": [(1597173372,1597173375),(1597173373,1597173375),
             (1597173374,1597173375),(1597173369,1597173374)]}
CONTENDER = (1597173372,1597173375)


def digest(data):
    return sha256(data).hexdigest()


def require(ok, why):
    if not ok:
        raise ValueError(why)


def replay(book, prepared):
    """The only data dependencies of a sharp primary edge are the two earlier inventories."""
    values = prepared.copy()
    out = {}
    for a,b in book:
        pre=(values[a],values[b])
        strict=int(set(pre)=={0,2})
        if strict:
            values[a]=values[b]=1
        out[a,b]=(*pre,strict)
    return out


def directions(book_read,births):
    found=[]
    for a,b in births:
        status=book_read[tuple(sorted((a,b)))]
        if status[2]!=1:
            return None
        # The retained collar convention reads +2 when the first endpoint
        # is double. Reflecting a receiver does not create a second fact.
        found.append(status[1 if a>b else 0]//2)
    return tuple(found)


def install_runner(folder):
    src=HERE/"primary_reference.cpp"
    result=folder/"reader"
    table=decompress((KERNEL/"tables.bin.gz").read_bytes())
    require(digest(table)==TABLE_SHA,"Response table changed")
    folder.joinpath("tables.bin").write_bytes(table)
    subprocess.run(["c++","-std=c++17","-O2","-I",str(KERNEL),str(src),"-o",str(result)],check=True)
    return result


def check_cpp(book, native, cases, rows, folder, runner, seed):
    owners=tuple(sorted(native))
    number={a:i for i,a in enumerate(owners)}
    wires={edge for e in book for edge in (e,e[::-1])}
    for files,v in (("keys",b"".join(struct.pack("<Q",a) for a in owners)),
       ("links",b"".join(struct.pack("<I",number[b] if (a,b) in wires else 0xffffffff)
                      for a in owners for b in native[a]["peers"])),
       ("reverse",b"".join(native[a]["reverse"] for a in owners)),
       ("ports",b"".join(native[a]["ports"] for a in owners)),
       ("loads",bytes(v[a] if v else 255 for v in cases for a in owners))):
        (folder/files).write_bytes(v)
    subprocess.run([str(runner),str(folder),str(folder/"tables.bin"),str(len(owners)),str(seed),str(len(cases))],check=True)
    raw=(folder/"replies").read_bytes()
    require(len(raw)==48*len(cases)*len(owners),"Native output shape changed")
    checks=0
    for k,packet in enumerate(rows):
        def read(a,b):
            s=native[a]["peers"].index(b)
            return raw[(k*len(owners)+number[a])*48+4+s]
        for (a,b),(x,y,q) in packet.items():
            require(read(a,b)==x+4*y+16*q and read(b,a)==y+4*x+16*q,
                    "Native C++ edge differs from exact prefix replay")
            checks+=2
    return checks


def selected_cases(archive, run, sites, folder, runner):
    root=archive/run
    manifest=(root/"manifest.json").read_bytes()
    require(digest(manifest)==MANIFESTS[run],"Wrong certified cut")
    m=json.loads(manifest)
    require(m["release"]==RELEASE and m["run"]==run,"Wrong law")
    require(digest((KERNEL/"coupled_run.cpp").read_bytes())==m["native_kernel_sha256"],"Wrong C++ primary kernel")
    require(digest((KERNEL/"boundary_closure.hpp").read_bytes())==BOUNDARY_SHA,"Wrong closure implementation")
    elect_path=f"{run}/material/electric-summary.json"
    raw=(archive/elect_path).read_bytes()
    require(digest(raw)==m["files"][elect_path]["sha256"],"Wrong electric readout journal")
    electric=json.loads(raw)
    require(electric["release"]==RELEASE and electric["seed"]==m["seed"] and
        digest((KERNEL/"electric_run.cpp").read_bytes())==m["electric_kernel_sha256"]==electric["producer_sha256"] and
        electric["electric_sha256"]==m["electric_sha256"] and electric["charge_thirds"]==[0,1,1,1,0,-3,-3],
        "Wrong mounted signed-current producer")
    tools=("keys.u64", "neighbors.u32","ports.u8","reverse.u8","rows.u8","core-mask.u8","electric.i8")
    widths=(8,12,3,3,48,1,8)
    with ExitStack() as stack:
        inputs={}
        for k,w in zip(tools,widths,strict=True):
            file=root/"material"/k
            require(file.stat().st_size==w*m["owners"]==m["files"][f"{run}/material/{k}"]["bytes"],
                    "Wrong material extent")
            inputs[k]=stack.enter_context(mmap.mmap(stack.enter_context(file.open("rb")).fileno(),0,access=mmap.ACCESS_READ))
        def key(i):
            return struct.unpack_from("<Q",inputs["keys.u64"],i*8)[0]
        @cache
        def index(k):
            a,b=0,m["owners"]
            while a<b:
                j=(a+b)//2
                if key(j)<k:
                    a=j+1
                else:
                    b=j
            require(a<m["owners"] and key(a)==k,"Missing named owner")
            return a
        @cache
        def vertex(a):
            i=index(a)
            row=inputs["rows.u8"][48*i:48*(i+1)]
            require(row[47]==1 and inputs["core-mask.u8"][i]==1,"Predecessor outside reporting core")
            peers=tuple(key(j) for j in struct.unpack_from("<III",inputs["neighbors.u32"],12*i))
            return {"row":row,"peers":peers,"ports":inputs["ports.u8"][3*i:3*i+3],
                    "reverse":inputs["reverse.u8"][3*i:3*i+3],"ballot":struct.unpack_from("<Q",row,14)[0]}
        @cache
        def contact(a,b):
            x,y=vertex(a),vertex(b)
            i,j=x["peers"].index(b),y["peers"].index(a)
            require(x["reverse"][i]==j and y["reverse"][j]==i and x["ballot"]!=y["ballot"],
                    "Wrong opposite booked port")
            r,s=x["row"],y["row"]
            w,z=r[4+i],s[4+j]
            enrolled=bool((r[7]>>i)&(s[7]>>j)&1)
            rank=struct.unpack_from("<H",r,8+2*i)[0]
            require(rank==struct.unpack_from("<H",s,8+2*j)[0] and (rank>0)==enrolled and
                    z==(w&240)|((w&3)<<2)|((w>>2)&3) and w>>4 in (0,1,3) and enrolled==(w>>4!=3),
                    "Owners disagree on the same contact")
            order=(-max(x["ballot"],y["ballot"]),-min(x["ballot"],y["ballot"]))
            return order, enrolled, (w&3,(w>>2)&3,w>>4),rank
        summary={}
        for name, fixture_edges in sites.items():
            # No accepted packet depends on stock once its higher priority
            # incident enrolled predecessors have been replayed. Refused
            # opportunities make no write to material.
            depend=set()
            def close(a,b):
                e=tuple(sorted((a,b)))
                if e in depend:
                    return
                order,active,_,_=contact(*e)
                require(active,"Birth or dependency declined")
                depend.add(e)
                for p in e:
                    for q in vertex(p)["peers"]:
                        f=tuple(sorted((p,q)))
                        if contact(*f)[1] and contact(*f)[0]<order:
                            close(*f)
            for edge in fixture_edges:
                close(*edge)
            book=tuple(sorted(depend,key=lambda e:contact(*e)[0]))
            require(list(book)==BOOK[name],"The archived Book differs from the checked proof")
            bits={p for e in fixture_edges for p in e}
            require(len(bits)==4,"Sources are not disjoint")
            owners={p for e in book for p in e}
            guard=sorted(owners-bits)
            native={a:vertex(a) for a in owners}
            orig={a:r["row"][0] for a,r in native.items()}
            baseline=replay(book,orig)
            require(all(before==contact(*e)[2] for e,before in baseline.items()),"No-change replay differs from archive")
            require(all(baseline[tuple(sorted(x))][2]==1 for x in fixture_edges),"Native source not strict")
            fields=[]
            for a,b in book:
                aa,bb=[struct.unpack_from("<8b",inputs["electric.i8"],8*index(j)) for j in (a,b)]
                s,t=native[a]["peers"].index(b),native[b]["peers"].index(a)
                require(aa[s]==-bb[t] and aa[s]!=-128,"Both receivers must agree on the signed read")
                if baseline[a,b][2]==1:
                    x,y,_=baseline[a,b]
                    bit=digest(b"reciprocal-seam-electric\0"+struct.pack("<QQQQ",
                        m["seed"],electric["shot"],a,b))
                    final_left=0 if int(bit[:2],16)&1 else -3
                    start_left=-3 if x==2 else 0
                    require((aa[5],aa[6],aa[s])==(start_left,final_left,final_left-start_left) and
                            (bb[5],bb[6])==(-3-start_left,-3-final_left),"Wrong signed birth reading")
                else:
                    require(aa[s]==0,"A quiet edge should carry zero primary charge")
                fields.append({"ordered_endpoints":[a,b],"outward_charge_thirds":[aa[s],bb[t]]})
            cases=[None]
            reads=[baseline]
            plain=dict.fromkeys(WORDS,0)
            counts=dict.fromkeys(WORDS,0)
            guard_bins=[[0]*3 for _ in range(2)]
            fixed={}
            for word in WORDS:
                initial={p:q for (a,b),bit in zip(fixture_edges,word,strict=True)
                         for p,q in ((a,2*bit),(b,2-2*bit))}
                for other in product(range(3),repeat=len(guard)):
                    prep=initial|dict(zip(guard,other,strict=True))
                    shot=replay(book,prep)
                    cases.append(prep)
                    reads.append(shot)
                    result=directions(shot,fixture_edges)
                    if result is not None:
                        require(result==word,"An admitted birth changed a sign")
                        plain[word]+=1
                        counts[word]+=5**other.count(1)
                        if name=="held":
                            guard_bins[word[0]][other[0]]+=WEIGHT[other[0]]
                    if all(q==orig[a] for a,q in zip(guard,other,strict=True)):
                        fixed[str(word)]={"accepted":result is not None,
                          "selected_birth_reads":[shot[tuple(sorted(e))] for e in fixture_edges]}
                        if name=="held":
                            fixed[str(word)]["competing_earlier_read"]=shot[CONTENDER]
            if name=="ordinary":
                require(list(counts.values())==[1548]*4 and list(plain.values())==[28]*4 and
                        all(v["accepted"] for v in fixed.values()),"Original forest differs")
            else:
                require(list(counts.values())==[6]*4 and list(plain.values())==[2]*4 and
                        [x["accepted"] for x in fixed.values()]==[True,True,False,False],"Held competition differs")
            comparisons=check_cpp(book,native,cases,reads,folder,runner,m["seed"])
            # The conditional law supplies exact statistical readings,
            # without calling the four source words a global state.
            total=sum(counts.values())
            signed=lambda b:2*(2*b-1)
            def mean(f):
                return sum(Fraction(n,total)*f(*w) for w,n in counts.items())
            left=mean(lambda a,b:signed(a))
            right=mean(lambda a,b:signed(b))
            v1=mean(lambda a,b:signed(a)**2)-left**2
            v2=mean(lambda a,b:signed(b)**2)-right**2
            corr=mean(lambda a,b:signed(a)*signed(b))-left*right
            v3=mean(lambda a,b:(signed(a)+signed(b))**2)-(left+right)**2
            require((v1,v2,corr,v3)==(4,4,0,8),"Conditional quadrature does not hold")
            summary[name]={"observing_births":fixture_edges,
              "dependency_receipts":[{"endpoints":e,"native_rank":contact(*e)[3],"preload_and_decision":baseline[e]} for e in book],
              "certified_signed_electric_receipts":fields,
              "guard_initial_archived_load":{a:orig[a] for a in guard},
              "all_archived_initial_loads_on_primary_support":orig,
              "fixed_guard_outcomes":fixed,
              "weighted_accepted_independent_load_words":list(counts.values()),
              "accepted_sharp_patterns":list(plain.values()),
              "accepted_primary_orientations_normalized":[str(Fraction(v,total)) for v in counts.values()],
              "word_order":WORDS,
              "actual_seed_used_for_book":m["seed"],
              "positive_birth_likelihood_given_fixed_book_and_independent_loads":str(Fraction(total,7**len(owners))),
              "causally_enumerated_cases_plus_baseline":len(cases),"native_cpp_directed_endpoint_reads_verified":comparisons,
              "sign_readings":{"variance_first":int(v1),"variance_second":int(v2),"covariance":int(corr),"variance_sum":int(v3)}}
            if name=="held":
                require(guard==[1597173372] and guard_bins==[[0,10,2],[2,10,0]],"Guard selection changed")
                mean_guard=sum(Fraction(n,total)*(q-1) for r in guard_bins for q,n in enumerate(r))
                joint=sum(Fraction(n,total)*signed(b)*(q-1)
                          for b,r in enumerate(guard_bins) for q,n in enumerate(r))
                require(mean_guard==0 and joint-left*mean_guard==Fraction(-1,3),"Guard covariance changed")
                affine=[]
                for b,r in enumerate(guard_bins):
                    a,c=(6,0) if b else (0,6)
                    branch=repair_terms(a,c)
                    require(sum(Fraction(str(t.amplitude**2)) for t in branch)==1,"Unnormalized native flux")
                    for q,n in enumerate(r):
                        for t in branch:
                            affine.append((q-1,t.flux,Fraction(n,total)*Fraction(str(t.amplitude**2))))
                output_mean=lambda pow:sum(f**pow*w for _,f,w in affine)
                mixed=lambda pow:sum(g*f**pow*w for g,f,w in affine)-mean_guard*output_mean(pow)
                require(mixed(1)==Fraction(-1,4) and mixed(2)==0,"Flux-collar correspondence differs")
                summary[name]["guard_and_first_collar"]={"guard":guard[0],
                    "weighted_joint_counts_negative_then_positive_vs_load012":guard_bins,
                    "guard_score":"load minus one","first_collar_sign":"minus or plus two",
                    "covariance_after_conditioning_both_births":str(joint-left*mean_guard),
                    "guard_covariance_with_born_primary_flux_in_charge_thirds":str(mixed(1)),
                    "guard_covariance_with_primary_flux_squared":str(mixed(2)),
                    "covariance_after_shuffling_confirmed_guard_records_at_same_marginals":"0"}
    raw_path=f"api/{run}/versions.json"
    raw=(archive/raw_path).read_bytes()
    require(digest(raw)==m["files"][raw_path]["sha256"],"Wrong first receipt versions")
    info=json.loads(raw)
    receipt=(archive/m["receipt"]).read_bytes()
    require(digest(receipt)==m["files"][m["receipt"]]["sha256"],"Wrong named receiver receipt")
    receiver=json.loads(receipt)
    require(info["observer"]==receiver["observer_native_address"] and
        int(receiver["observer_native_address"])-int(receiver["key_offset_base"])==1597151118,
        "The first-receipt register is not observer 0")
    entry=f"api/{run}/version-entries.bin"
    require(info["entry_bytes"]==9 and
            info["entries_sha256"]==m["files"][entry]["sha256"] and
            (archive/entry).stat().st_size==m["files"][entry]["bytes"],"Wrong first receipt index")
    offsets=info["offsets"][:59]
    with (archive/entry).open("rb") as f:
        prefix=f.read(offsets[-1]*9)
    original=summary["held"]["all_archived_initial_loads_on_primary_support"]
    capture={}
    for v,(a,b) in enumerate(zip(offsets,offsets[1:])):
        for site,tag in struct.iter_unpack("<QB",prefix[9*a:9*b]):
            if site in original:
                require(site not in capture,"Duplicate first receipt")
                capture[site]=(v,*divmod(tag,4))
    require(capture.keys()==original.keys() and all(capture[k][-1]==x for k,x in original.items()),
            "Observer 0 archive does not carry the original load on the full guard comparison")
    rd=summary["held"]["guard_and_first_collar"]
    rd["archived_first_receipts_all_five_owners_version_slot_load"]=capture
    rd["first_complete_receiver_version_not_time"]=max(x[0] for x in capture.values())
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,default=ARCHIVE)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    with TemporaryDirectory(prefix="oph-primary-") as tmp:
        folder=Path(tmp)
        exe=install_runner(folder)
        readings={r:selected_cases(args.archive,r,fixture(),folder,exe) for r in MANIFESTS}
    lo,hi=readings.values()
    require(lo==hi,"Cuts disagree on the upstream Book")
    result={"release":RELEASE,"run_manifest_sha256":MANIFESTS,"same_on_both_cuts":True,
       "reference_scope":"Exact under independent seven-slot ordinary initialization on the finite support, conditional on the archived Book and both births. Not a claim of independent pseudorandom results conditional on a common seed.",
       "separate_matched_exit":"Each retained two-birth orientation has the same accepted probability 1/4 under the prior certified Collider term; after that exit its four coin pairs also have equal weight.",
       "readings":lo}
    out=json.dumps(result,indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"primary-reference.json").read_text(),"Observed reference results changed")
        print("Verified the archived primary dependency Books, all native directed reads and the two fair conditional references.")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
