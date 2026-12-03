"""Join the registered smaller charged faces to the exact formations and receivers in the largest catalogue."""
import argparse
from contextlib import closing
import json
from pathlib import Path

from measure import digest, open_db, require


def compare(small, controls, folder, manifest):
    run=small["run"];radius=int(run.split("-r")[1]);base=int(small["address_base"])
    sample=small["faces"]["examples"]["lower_z"]
    exposed=next(x for x in controls if x["run"]==run)
    local=exposed["component_id"]-radius*10**10
    target=7904*10**10+local
    shard=next(p for p in manifest["parts"] if p["first"]<=target<=p["last"])
    matches=[]
    with closing(open_db(folder,shard)) as db:
        require(db.execute("SELECT curl,electric_circulation_thirds FROM faces WHERE component_id=? AND face_id=?",
                (target,sample["face_id"])).fetchall()==[(sample["collar_sum"],sample["electric_circulation_thirds"])],"Different enclosed face")
        for pair,reading,tag in zip(sample["strict_oriented_edges"],sample["signed_strict_readings"],sample["three_terminal_records"]):
            o,p=(int(s)-base for s in pair);first,second=sorted((o,p))
            rows=db.execute("SELECT first_slot,second_slot,formation_rank,first_primary_flux_thirds,second_primary_flux_thirds,"
                            "first_row,second_row,first_gateway_byte,second_gateway_byte,first_initial_charge_thirds,first_settled_charge_thirds,"
                            "second_initial_charge_thirds,second_settled_charge_thirds FROM seams "
                            "WHERE component_id=? AND first_offset=? AND second_offset=?",(target,first,second)).fetchall()
            require(len(rows)==1,"Incorrect strict edge multiplicity")
            x,y,rank,f,g,ar,br,aw,bw,ai,af,bi,bf=rows[0]
            s,t,out,back,row_a,row_b,m,n,initial,settled=(x,y,f,g,ar,br,aw,bw,ai,af) if o==first else (y,x,g,f,br,ar,bw,aw,bi,bf)
            require((s,t,rank,out,back,m&3,n&3,initial,settled)==(reading["slot"],reading["reverse_slot"],reading["formation_rank"],
                   reading["primary_flux_thirds"],reading["reverse_primary_flux_thirds"],reading["before_load"],reading["partner_before_load"],reading["initial_charge_thirds"],reading["settled_charge_thirds"]),
                   "Reporting gateway, custody, rank or signed flux differs")
            shots=db.execute("SELECT receiver_offset,receiver_row,active_axis,corrected_active,booked_outward_thirds,booked_returned_thirds "
                             "FROM deliveries WHERE component_id=? AND source_offset=? AND partner_offset=?",(target,first,second)).fetchall()
            booked=db.execute("SELECT disposition,source_terminal_status,receiver_offset FROM seam_dispositions "
                              "WHERE component_id=? AND source_offset=? AND partner_offset=?",(target,first,second)).fetchone()
            require(booked is not None,"Missing registered booking disposition")
            expected_disposition={"no_booked_terminal":"no_terminal_acquisition","original_partner":"original_partner",
                                  "halo_receiver":"receiver_in_halo"}.get(tag,"third_in_core")
            require(booked[0]==expected_disposition and (int(booked[1])==1)==(tag!="no_booked_terminal"),
                    "Large-cut terminal booking disposition differs")
            expected=[d for d in sample["third_receipts"] if int(d["source"])-base==first and int(d["partner"])-base==second]
            require(len(shots)==len(expected),"Different third booking multiplicity")
            for (receiver,rx,axis,bit,f,g),e in zip(shots,expected):
                require(booked[2]==receiver and (base+receiver,axis,bit,f,g)==(int(e["receiver"]),e["active_axis"],e["corrected_active"],
                        e["booked_outward_thirds"],e["booked_returned_thirds"]),"Third receiver or electric copy changed")
            matches.append(dict(first_oriented_offset=o,second_oriented_offset=p,large_dense_rows=[row_a,row_b],
                formation_rank=rank,primary_flux_thirds=out,initial_charge_thirds=initial,settled_charge_thirds=settled,terminal_record=tag,large_booking_disposition=booked[0],distinct_receiver_count=len(shots)))
    return dict(smaller_run=run,smaller_component_id=exposed["component_id"],large_component_id=target,
                same_native_face=sample["face_id"],signed_collar=sample["collar_sum"],electric_circulation_thirds=sample["electric_circulation_thirds"],
                large_sqlite=shard,same_three_formation_records_and_enrolled_receivers=matches)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("large_catalogue",type=Path);p.add_argument("study",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();manifest=json.loads((a.large_catalogue/"catalogue.json").read_bytes())
    large=json.loads((a.study/"level202-r7904.json").read_bytes())
    require(large["catalogue_sha256"]==digest(a.large_catalogue/"catalogue.json") and manifest["run"]==large["run"],"Wrong large catalogue")
    controls=json.loads((a.study/"discriminator.json").read_bytes())
    matches=[compare(json.loads((a.study/(r+".json")).read_bytes()),controls,a.large_catalogue,manifest)
             for r in ("level202-r2582","level202-r3000")]
    out=dict(run=large["run"],catalogue_sha256=large["catalogue_sha256"],reader_sha256=digest(Path(__file__)),matches=matches)
    a.output.write_text(json.dumps(out,indent=2)+"\n")
