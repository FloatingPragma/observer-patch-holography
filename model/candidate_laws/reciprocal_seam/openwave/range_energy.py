"""Compare charge-pair readings and clock exposures at two recorded detector baselines."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
RECEIPT = HERE.parent / "v3/runs/level202-r3000/level202-central.json"


def read(folder):
    receipt = json.loads(RECEIPT.read_text())
    size = receipt["buffered_owners"]
    hashes = {}
    def load(name, dtype, shape):
        with (folder / name).open("rb") as f:
            hashes[name] = file_digest(f, "sha256").hexdigest()
        if hashes[name] != receipt["inputs_sha256"][name]:
            raise ValueError("Input digest mismatch: " + name)
        return np.memmap(folder/name, mode="r", dtype=dtype, shape=shape)
    rows = load("rows.u8","u1",(size,48))
    graph = load("neighbors.u32","<u4",(size,3))
    reverse = load("reverse.u8","u1",(size,3))
    core = load("core-mask.u8","u1",(size,))
    keys = load("keys.u64","<u8",(size,))
    sources = np.flatnonzero((core == 1) & (rows[:,2] == 2) & (rows[:,22] == 1))
    strict, slot = rows[sources,3],rows[sources,23]
    if np.any((strict > 2) | (slot > 2)):
        raise ValueError("Booked station lacks a gateway")
    partner, receiver = graph[sources,strict],graph[sources,slot]
    admitted = (partner < size) & (receiver < size)
    admitted[admitted] = (core[partner[admitted]] == 1) & (core[receiver[admitted]] == 1)
    sources,partner,receiver,strict,slot = (a[admitted] for a in (sources,partner,receiver,strict,slot))
    r = rows[sources]
    back = reverse[sources,slot]
    other = reverse[sources,strict]
    local = r[np.arange(len(r)),4+strict]
    swapped = (local&240) | ((local&3)<<2) | ((local>>2)&3)
    if (np.any(graph[receiver,back] != sources) or np.any(graph[partner,other] != sources)
            or np.any(local>>4 != 1) or np.any(rows[partner,4+other] != swapped)):
        raise ValueError("Missing agreed formation or return route")
    if np.any(((r[:,7] >> slot) & (rows[receiver,7] >> back) & 1) == 0) or np.any(
            ((r[:,7] >> strict) & (rows[partner,7] >> other) & 1) == 0):
        raise ValueError("Missing endpoint enrollment")
    raw,corr = r[:,35],r[:,36]
    if (np.any(rows[receiver,37+back] != 16 + 2*(raw&1) + (corr&1))
            or np.any(rows[partner,45] != r[:,34]>>2)
            or np.any(rows[partner,46] != (raw>>1) + (corr&2))):
        raise ValueError("Peer detector copies disagree")
    # The source is adjacent to both stations. Test directly that two distinct
    # endpoints are not adjacent to one another before assigning graph distance 2.
    reunites = partner == receiver
    if np.any((~reunites) & np.any(graph[partner] == receiver[:,None],axis=1)):
        raise ValueError("A triangle changes the registered detector separation")
    exposures = r[:,40:44].copy().view("<u2")
    outputs = {}
    settings = []
    for label,pick in (("reunited",reunites),("separated_two_links",~reunites)):
        data = r[pick]
        idle = (data[:,29] == 0) & (data[:,34] == 10)
        pulse = (data[:,29] >= 1) & (data[:,29] <= 24) & (data[:,34] == 10)
        different = (data[:,36]&1) != ((data[:,36]>>1)&1)
        combined = np.column_stack((data[:,24],data[:,29],exposures[pick]))
        unique = np.unique(combined,axis=0)
        by_setting = {(int(chart),int(trial)):(int(first),int(last)) for chart,trial,first,last in unique}
        if len(by_setting) != len(unique):
            raise ValueError("Multiple exposures at one chart and drive")
        settings.append(by_setting)
        witness = np.flatnonzero(pick & (r[:,29] == 0) & (r[:,34] == 10))[0]
        base = int(receipt["key_offset_base"])
        outputs[label] = {"verified_formed_pair_comparisons":int(pick.sum()),
                          "Z_Z_idle_opposite_then_total":[int(different[idle].sum()),int(idle.sum())],
                          "Z_Z_one_pulse_opposite_then_total":[int(different[pulse].sum()),int(pulse.sum())],
                          "observed_chart_pulse_settings":len(by_setting),
                          "destination_with_a_further_booked_emission":int((rows[receiver[pick],22] == 1).sum()),
                          "named_idle_Z_Z_example":{"source_partner_receiver":[str(base+int(keys[i])) for i in
                                                   (sources[witness],partner[witness],receiver[witness])],
                                                   "original_partner_code_charge":int((corr[witness]>>1)&1)-1,
                                                   "receiving_code_charge":int(corr[witness]&1)-1,
                                                   "outbound_return_exposure_units":exposures[witness].tolist()}}
    shared = settings[0].keys() & settings[1].keys()
    counts = {"both_baselines_observed_at_same_chart_and_pulse": len(shared),
              "common_settings_with_different_recorded_exposures":
                  sum(settings[0][key] != settings[1][key] for key in shared)}
    return {"candidate":"Reciprocal Seam v3","level":202,"seed":receipt["base_seed"],
            "input_hashes":hashes,"domain":"All terminal formed-stock bookings with source, partner and receiver in the certified core. Distance is enrolled gateway hops between partner and active detector, not physical radar distance.",
            "baseline_results": outputs,"cross_baseline":counts}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("level202_material", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = read(args.level202_material)
    if args.verify:
        if json.loads((HERE / "range-energy.json").read_text()) != result:
            raise ValueError("Registered result differs")
    else:
        print(json.dumps(result,indent=2))
