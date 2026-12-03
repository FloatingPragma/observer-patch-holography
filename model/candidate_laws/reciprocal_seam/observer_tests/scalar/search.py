"""Search the complete booked two-stock scalar readout and test its independent clock.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import (
    NativePreparation, TABLE_HASH, build_table,
)
from model.candidate_laws.reciprocal_seam.level202_observer import file_hash
from model.candidate_laws.reciprocal_seam.particles.source_intervention import journals

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"
SHAPE = (120, 157, 3, 3)
HELD_SHAPE = (120,157,24)
V2_COUNTS_HASH = "990c087eb90a0706ed7cf50ff00f4d5ea93e9b8578eb0a4399d8f3c8f1e41c0b"


def response_tables(table):
    raw = table.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TABLE_HASH or raw[:8] != b"RSCPv2\0\0":
        raise ValueError("Wrong registered detector calibration")
    shape = (*SHAPE, 2)
    count = math.prod(shape)
    data = np.frombuffer(raw, dtype="<f8", count=count, offset=len(raw)-8*count).reshape(shape)
    matrices = np.moveaxis(data, -1, 2)
    orthogonal = matrices @ np.swapaxes(matrices, -1, -2)
    error = float(np.max(np.abs(orthogonal-np.eye(3))))
    if error > 1e-10 or np.max(np.abs(np.linalg.det(matrices)+1)) > 1e-10:
        raise ValueError("Calibrated word differs from a rotated singlet")
    held_shape = (*HELD_SHAPE,2)
    held_offset = len(raw)-8*(count+math.prod(held_shape))
    held = np.frombuffer(raw,dtype="<f8",offset=held_offset,count=math.prod(held_shape)).reshape(held_shape)
    if held.min() < -1e-12 or held.max() > 1+1e-12:
        raise ValueError("Invalid held-reference probabilities")
    return data, held, {"signed_charts":120, "port_words":157, "arms":2,
                  "orthogonal_matrices":len(matrices.reshape(-1,3,3)),
                  "maximum_orthogonality_error":error}


def collect(directory, level):
    if level == 10:
        receipt = json.loads(archived_run_path("level10-observer0.json").read_text())
        n = receipt["reporting_owners"]
        native = receipt["native_input_provenance"]
        pins = {"rows.u8":native["rows_sha256"], **native["geometry_sha256"]}
    else:
        receipt = json.loads(archived_run_path("level202-r3000/level202-central.json").read_text())
        n, pins = receipt["buffered_owners"], receipt["inputs_sha256"]
    used = ["rows.u8", "neighbors.u32", "reverse.u8"]
    if level == 202:
        used.append("core-mask.u8")
    for name in used:
        if file_hash(directory/name) != pins[name]:
            raise ValueError(f"{name} differs from the registered Level {level} input")
    rows = np.memmap(directory/"rows.u8", dtype="u1", mode="r", shape=(n,48))
    peers = np.memmap(directory/"neighbors.u32", dtype="<u4", mode="r", shape=(n,3))
    rev = np.memmap(directory/"reverse.u8", dtype="u1", mode="r", shape=(n,3))
    mask = None if level == 10 else np.memmap(directory/"core-mask.u8", dtype="u1", mode="r", shape=(n,))
    counts = np.zeros((3, math.prod(SHAPE)), dtype="i8")
    held_counts = np.zeros((3,math.prod(HELD_SHAPE)),dtype="i8")
    collars = np.zeros(8,dtype="i8")
    third = 0
    for start in range(0,n,1<<18):
        data = rows[start:start+(1<<18)]
        take = data[:,22]==1
        if mask is not None:
            take &= mask[start:start+len(data)] == 1
        collars += np.bincount(data[take,44],minlength=8)
        held = data[take & (data[:,2]==1)]
        held_positions = np.ravel_multi_index((held[:,24],held[:,29],held[:,30]),HELD_SHAPE)
        for index,sample in enumerate((held_positions,held_positions[held[:,31]==1],held_positions[held[:,32]==1])):
            held_counts[index] += np.bincount(sample,minlength=math.prod(HELD_SHAPE))
        take &= data[:,2]==2
        data = data[take]
        source = start + np.flatnonzero(take)
        if not len(source):
            continue
        recv, partner = peers[source,data[:,23]], peers[source,data[:,3]]
        back = rev[source,data[:,23]]
        a, b = data[:,34]%4, data[:,34]//4
        if (np.any(peers[recv,back] != source) or np.any(a>2) or np.any(b>2)
                or np.any(data[:,35:37]>3) or np.any(rows[partner,45] != b)):
            raise ValueError("Weak-pair booking lacks recorded conditions")
        raw, corrected = data[:,35], data[:,36]
        if (np.any(rows[recv,37+back] != (16 | ((raw&1)<<1) | (corrected&1))) or
                np.any(rows[partner,46] != ((raw>>1) | ((corrected>>1)<<1)))):
            raise ValueError("The source, untouched partner and booked receiver disagree")
        third += np.count_nonzero(recv != partner)
        positions = np.ravel_multi_index((data[:,24],data[:,29],a,b),SHAPE)
        for index, sample in enumerate((positions, positions[(raw==0)|(raw==3)],
                                        positions[(corrected==0)|(corrected==3)])):
            counts[index] += np.bincount(sample, minlength=math.prod(SHAPE))
    return counts.reshape(3,*SHAPE), held_counts.reshape(3,*HELD_SHAPE), {
        "reporting_observers":receipt["reporting_owners"], "third_receiver":int(third),
        "collar_counts_by_sign_copy_reunion_little_endian_bits":collars.tolist(),
        "material_rows_sha256":pins["rows.u8"]}


def search_counts(data, coefficients):
    n, raw, corrected = data
    if np.any(n<0) or any(np.any((e<0)|(e>n)) for e in (raw,corrected)):
        raise ValueError("Impossible detector census")
    sampled = n>0
    # Joint 95% control for all template projections and all single-cell residuals,
    # across the two v3 and one prior board, including both arms.
    projection_log = math.log(2*(3*2*158)/.025)
    channel_log = math.log(2*(3*2*math.prod(SHAPE))/.025)
    result = {"acquired_pairs":int(n.sum()), "populated_chart_word_axis_cells":int(sampled.sum()),
              "distinct_charts":int(np.count_nonzero(n.sum(axis=(1,2,3)))),
              "distinct_words":int(np.count_nonzero(n.sum(axis=(0,2,3))))}
    for label, arm, equal in (("raw",0,raw),("corrected",1,corrected)):
        c = coefficients[...,arm]
        score = ((2*equal-n)*c).sum(axis=(0,2,3))
        info = (n*c**2).sum(axis=(0,2,3))
        if np.any(info<=0):
            raise ValueError("Missing information for a complete word search")
        fit = score / info
        widths = np.sqrt(2*projection_log/info)
        global_fit = float(score.sum()/info.sum())
        global_width = math.sqrt(2*projection_log/info.sum())
        deviations = np.zeros_like(c)
        deviations[sampled] = np.abs(2*equal[sampled]-n[sampled]-n[sampled]*c[sampled])/np.sqrt(2*n[sampled]*channel_log)
        worst = tuple(int(i) for i in np.unravel_index(np.argmax(deviations),SHAPE))
        result[label] = {"common_scale":global_fit, "simultaneous_interval":[global_fit-global_width,global_fit+global_width],
            "word_scales":fit.tolist(), "word_halfwidths":widths.tolist(),
            "words_excluding_unit_scale":np.flatnonzero(np.abs(fit-1)>widths).tolist(),
            "channel_cells_excluding_angular_model":int(np.count_nonzero(deviations>1)),
            "largest_cell_deviation_over_simultaneous_bound":float(deviations[worst]),
            "worst_cell_chart_word_active_axis_partner_axis":worst,
            "worst_cell_count_and_equal":[int(n[worst]),int(equal[worst])]}
    return result


def held_control(counts, probabilities):
    n = counts[0]
    used = n>0
    if any(np.any((clicks<0)|(clicks>n)) for clicks in counts[1:]):
        raise ValueError("Impossible held-stock detections")
    family_log = math.log(2*(3*2*math.prod(HELD_SHAPE))/.05)
    result = {"booked_measured_references":int(n.sum()),
              "populated_chart_word_blade_cells":int(np.count_nonzero(used)),
              "observed_blades":int(np.count_nonzero(n.sum(axis=(0,1))))}
    for arm,label in enumerate(("raw","corrected")):
        widths = np.sqrt(n[used]*family_log/2)
        deviation = np.abs(counts[1+arm][used]-n[used]*probabilities[...,arm][used])/widths
        result[label] = {"cells_excluding_calibration":int(np.count_nonzero(deviation>1)),
                         "maximum_deviation_over_simultaneous_bound":float(deviation.max())}
    return result


def clock_controls(work, table):
    native = NativePreparation(work,table, release="20261201-coupled-v2")
    with np.load(archived_run_path(f"level2-seed{native.seed}.npz")) as ar:
        if not np.array_equal(native.untreated, ar["primary_rows"]):
            raise ValueError("Unmodified replay differs from the v3 pilot")
    owners = len(native.graph)
    inputs = np.full((owners,4),-1,dtype="<i2")
    inputs[:,0] = 1
    rows = np.empty((owners,48),dtype="u1")

    def material():
        if native.replay(native.table_path,owners,native.seed,native.graph.ctypes.data,
                         native.reverse.ctypes.data,native.ports.ctypes.data,inputs.ctypes.data,rows.ctypes.data):
            raise RuntimeError("Native intervention failed")

    material()
    singles = rows.copy()
    eligible = comparisons = changed_clock = changed_exposure = changed_hand_across_words = 0
    reversed_detector_changes = material_changes = 0
    named = None
    seams = 0
    scheduled = work/"scheduled"
    subprocess.run(["c++","-std=c++17","-O3",RUNS/"scheduled.cpp","-o",scheduled],check=True)
    reached = distant = distant_material_identical = 0
    native_distant = native_distant_changes = 0
    exceptions = []
    remote_example = None
    for a, neighbors in enumerate(native.graph):
        for slot,b in enumerate(map(int,neighbors)):
            if a>=b:
                continue
            seams += 1
            if singles[a,22] != 1 or neighbors[singles[a,23]] == b:
                continue
            route = int(singles[a,23])
            receiver = int(neighbors[route])
            back = int(native.reverse[a,route])
            inputs[[a,b],0] = (2,0)
            material()
            if not (rows[a,2]==2 and rows[a,3]==slot and rows[a,22]==1 and rows[a,23]==route):
                inputs[[a,b],0] = (1,1)
                continue
            eligible += 1
            hand_words = set()
            example = {}
            for word in range(157):
                inputs[a,1] = word
                records = []
                zero_word_arms = []
                for load_pair,kind in (((1,1),1),((2,0),2),((0,2),2)):
                    inputs[[a,b],0] = load_pair
                    material()
                    r = rows[a]
                    if (r[2]!=kind or r[22]!=1 or r[23]!=route or r[29]!=word
                            or (kind==2 and r[3]!=slot)):
                        raise ValueError("Matched intervention did not preserve the selected booking")
                    receipt = int(rows[receiver,37+back])
                    if receipt>>3 != kind:
                        raise ValueError("The receiving observation lost its material type")
                    exposure = (int(r[40])+256*int(r[41]), int(r[42])+256*int(r[43]))
                    records.append((int(r[24]),int(r[33]),exposure,receipt))
                    if word == 0:
                        zero_word_arms.append(rows.copy())
                quiet,pos,neg = records
                if quiet[0]!=pos[0] or pos[0]!=neg[0]:
                    raise ValueError("Instrument charts differ across controls")
                comparisons += 1
                changed_clock += int(len({r[1] for r in records})>1)
                changed_exposure += int(len({r[2] for r in records})>1)
                material_changes += int((quiet[3]&3)!=(pos[3]&3))
                reversed_detector_changes += int(pos[3]!=neg[3])
                hand_words.add(quiet[1])
                if word in (0,1,25):
                    example[str(word)] = {"raw_corrected_exposure_pi_over_six":quiet[2],
                        "clock_four_bits":quiet[1],"received_two_singles":quiet[3],
                        "received_formed":pos[3],"received_reversed_formed":neg[3]}
                if word == 0:
                    histories = [journals(native,arm,scheduled,work)[0] for arm in zero_word_arms]
                    # Reachability, supplying slots and first-arrival versions must agree.
                    reference = histories[0]
                    for alternate in histories[1:]:
                        if (not np.array_equal(reference==65535,alternate==65535) or
                                not np.array_equal(reference & 0xfff3, alternate & 0xfff3)):
                            raise ValueError("Changing the source altered enrolled report routes")
                    found = (reference[:,a]!=65535) & (reference[:,b]!=65535)
                    near_version = np.minimum(reference[:,a]>>4,reference[:,b]>>4)
                    remote = found & (near_version>=3)
                    reached += int(found.sum())
                    distant += int(remote.sum())
                    same_material = np.all(zero_word_arms[0]==zero_word_arms[1],axis=1)
                    same_material &= np.all(zero_word_arms[1]==zero_word_arms[2],axis=1)
                    distant_material_identical += int((remote & same_material).sum())
                    one = native.graph[[a,b]].ravel()
                    two = native.graph[one].ravel()
                    beyond = found.copy()
                    beyond[np.r_[[a,b],one,two]] = False
                    native_distant += int(beyond.sum())
                    native_distant_changes += int((beyond & ~same_material).sum())
                    for station in np.flatnonzero(remote & ~same_material):
                        changes = ((zero_word_arms[0][station] != zero_word_arms[1][station])
                                   | (zero_word_arms[1][station] != zero_word_arms[2][station]))
                        exceptions.append({"source":a,"partner":b,"observer":int(station),
                            "native_endpoint_distance":1 if station in one else (2 if station in two else "above two"),
                            "changed_local_material_byte_offsets":np.flatnonzero(changes).tolist()})
                    for hist,target in zip(histories,(0,2,2)):
                        load_a = ((hist[found,a]>>2)&3).astype("i2")
                        load_b = ((hist[found,b]>>2)&3).astype("i2")
                        if np.any(load_a+load_b!=2) or np.any((load_a-1)**2+(load_b-1)**2!=target):
                            raise ValueError("Recovered sharp-load comparison disagrees with the preparation")
                    if remote_example is None:
                        station = int(np.argmax(np.where(remote,near_version,0)))
                        if not remote[station]:
                            raise ValueError("No distant receiver of the two sharp readings")
                        remote_example = {"source":a,"partner":b,"observer":station,
                            "arrival_versions":[int(reference[station,i]>>4) for i in (a,b)],
                            "local_material_identical":bool(same_material[station]),
                            "loads_by_preparation":[[int((h[station,i]>>2)&3) for i in (a,b)] for h in histories],
                            "selection":"On the first qualifying seam choose the receiver maximizing the earlier arrival version; break ties by native address."}
            changed_hand_across_words += int(len(hand_words)>1)
            if named is None:
                named = {"source":a, "partner":b, "receiver":receiver, "settings":example,
                         "choice":"Lowest eligible native source and first eligible incident slot"}
            inputs[[a,b],0] = (1,1)
            inputs[a,1] = -1
    if eligible != 52 or comparisons != 157*eligible or seams != 480:
        raise ValueError("Matched Level 2 menu is incomplete")
    return {"native_seed":native.seed, "owners":owners, "undirected_seams":seams,
            "matched_third_receiver_seams":eligible,"words_per_seam":157,
            "three_arm_comparisons":comparisons,"matched_sphere_preparations":3*comparisons,
            "clock_four_bits_changed_across_stock_or_orientation":changed_clock,
            "exposure_changed_across_stock_or_orientation":changed_exposure,
            "seams_with_clock_response_to_word_exposure":changed_hand_across_words,
            "changed_receiver_detector_bits_two_singles_vs_pair":material_changes,
            "changed_receiver_observations_reversing_pair":reversed_detector_changes, "witness":named,
            "idle_journals":{"three_sphere_arms_per_seam":eligible*3,"individual_histories_run_through_seal":eligible*3*owners,
                "seam_observer_pairs_receiving_both_loads":reached,
                "seam_observer_pairs_with_both_arrivals_at_version_3_or_later":distant,
                "same_local_material_in_all_arms_in_distant_pairs":distant_material_identical,
                "differing_local_rows_in_late_report_pairs":exceptions,
                "pairs_reached_at_native_wiring_distance_at_least_three_from_both_origins":native_distant,
                "local_material_changed_in_these_native_distant_pairs":native_distant_changes,
                "orientation_even_score":"(n_source-1)^2 + (n_partner-1)^2 once both sharp initial readings have arrived",
                "distant_observer":remote_example}}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level10",type=Path)
    cli.add_argument("level202",type=Path)
    cli.add_argument("--tables",type=Path,help="Pinned tables.bin, otherwise regenerate")
    cli.add_argument("--v2-level13-counts",type=Path,help="Optional archived v2 calibration replicate")
    cli.add_argument("--output",type=Path,default=HERE/"higgs-search.json")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        table = args.tables or build_table(Path(tmp))
        calibration, held_calibration, geometry = response_tables(table)
        out = {"release":"20261201-versioned-v3","table_sha256":TABLE_HASH,"unitary_orbit_audit":geometry,
               "matched_formation_clock_test":clock_controls(Path(tmp),table),"boards":{}}
        for directory,level in ((args.level10,10),(args.level202,202)):
            records,held,meta = collect(directory,level)
            out["boards"][f"v3-level{level}"] = {**meta, **search_counts(records,calibration),
                "held_code_control":held_control(held,held_calibration)}
        if args.v2_level13_counts:
            if file_hash(args.v2_level13_counts)!=V2_COUNTS_HASH:
                raise ValueError("Level 13 counts differ from the v2 public manifest")
            with np.load(args.v2_level13_counts) as ar:
                records = [ar[k].astype("i8") for k in ("formed_n","formed_open_equal","formed_return_equal")]
                held = [ar[k].astype("i8") for k in ("unformed_n","unformed_open_plus","unformed_return_plus")]
            out["boards"]["v2-level13-calibration"] = {
                "counts_sha256":V2_COUNTS_HASH, "reporting_observers":20*4**13, **search_counts(records,calibration),
                "held_code_control":held_control(held,held_calibration)}
        args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("Matched controls",out["matched_formation_clock_test"]["three_arm_comparisons"])
    for name,board in out["boards"].items():
        print(name,board["acquired_pairs"],board["raw"]["simultaneous_interval"],board["corrected"]["simultaneous_interval"])


if __name__ == "__main__":
    main()
