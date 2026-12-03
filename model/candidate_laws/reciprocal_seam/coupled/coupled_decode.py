"""Decode the three registered cuts of a 48-byte coupled observer record."""
import struct

VERDICTS = {0:"quiet",1:"strict",3:"abstained"}
PAYLOAD = {0:"vacant_or_double",1:"prepared_choi_stock",2:"formed_weak_singlet_half"}
STATUS = {1:"acquired",2:"no_single_stock",3:"passive_formed_partner",4:"endpoint_declined",
          5:"ambiguous_pointed_frame",6:"outside_dependency_certificate",
          7:"lost_exclusive_sibling_reservation",8:"receiver_protects_formed_stock"}

def decode_record(data, *, schema, round_cut=None):
    if len(data)!=48 or schema["row_bytes"]!=48:
        raise ValueError("Expected a 48-byte coupled record")
    cut=2 if round_cut is None else round_cut
    if cut not in (0,1,2):
        raise ValueError("Recorded cuts are 0, 1 and 2")
    row=memoryview(data).cast("B")
    u16=lambda off: struct.unpack_from("<H",row,off)[0]
    record={"cut":cut,"prepared_home_load":int(row[0]),"sealed_gateway_offers":[bool(row[7]&(1<<s)) for s in range(3)],
            "owner_ballot":str(struct.unpack_from("<Q",row,14)[0])}
    if cut==0:return record
    encounters=[]
    for slot in range(3):
        value=row[4+slot]
        encounters.append(None if value==255 else {"slot":slot,"self_prepared_or_carried_load":value&3,
            "peer_prepared_or_carried_load":(value>>2)&3,"status":VERDICTS[value>>4],
            "book_dependency_depth":u16(8+slot*2)})
    record.update(final_home_load=row[1],payload=PAYLOAD[row[2]],formed_partner_slot=None if row[3]==255 else row[3],
                  book_receipts=encounters)
    meaning = schema.get("payload_interpretation", {}).get(record["payload"])
    if meaning:
        record["payload_interpretation"] = meaning
    if cut==1:return record
    status=STATUS[row[22]]
    terminal={"status":status,"route_slot":None if row[23]==255 else row[23],"dependency_certificate":bool(row[47])}
    if "terminal_reader" in schema:
        terminal["reader"] = schema["terminal_reader"]
    if row[22]==1:
        clock=row[33]
        terminal.update(signed_chart_index=row[24],source_mouth=row[25],receiver_mouth=row[26],launched_address=row[27],
            received_address=row[28],trial_index=row[29],clock_exposure_pi_over_six=[u16(40),u16(42)],
            clock_port_zero_clicks={"raw_return_cosine":clock&1,"raw_return_sine":(clock>>1)&1,"corrected_return_cosine":(clock>>2)&1,
                             "corrected_return_sine":(clock>>3)&1},signed_collar_control={"initial_phase":"-i" if row[44]&1 else "+i",
                "copy_orientation":bool(row[44]&2),"positive_reunion":bool(row[44]&4)})
        if row[2]==1:
            terminal.update(held_code_analyzer=row[30],joint_plus=[row[31],row[32]])
        else:
            terminal.update(weak_axes=[row[34]&3,row[34]>>2],weak_joint_bits=[
                {"active":row[i]&1,"original_partner":(row[i]>>1)&1} for i in (35,36)])
    arrivals=[]
    for slot in range(3):
        value=row[37+slot]
        if value==255:continue
        arrivals.append({"slot":slot,"stock":"prepared_choi_stock" if value&8 else "formed_weak_singlet_half",
                         "raw_sender_read":(value>>1)&1,"corrected_sender_read":value&1})
    terminal["receiver_comparison_copies"]=arrivals
    if row[45]!=255:
        terminal["original_partner_read"]={"axis":row[45],"raw_plus":row[46]&1,"corrected_plus":(row[46]>>1)&1}
    record["terminal"]=terminal
    return record
