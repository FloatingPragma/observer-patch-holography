"""Offline reconstruction of the historical address and new marginal return certificates."""
import gzip
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))


def check():
    history = read("history.json.gz")
    pilots = read("pilots.json.gz")
    n = history["swaps_per_port_and_clicks_per_meter"]
    radius = history["simultaneous_terminal_probability_radius"]
    recovered = []
    for lab in history["labs"]:
        final = {"native": 0, "quarter_exchange": 0, "sector_erasure": 0}
        for lot in lab["flights"]:
            home = lot["unsealed_source_edge"][0]
            for panel in lot["panels"]:
                for arm, bank in panel["readers"].items():
                    means = [x/n for x in bank["swap_plus"]]
                    high = [i for i, v in enumerate(means) if v - radius > 5/6]
                    low = sum(v + radius < 5/6 for v in means)
                    hit = high == [home] and low == 11
                    if arm == "native" and not hit:
                        raise ValueError("native address loss before 150")
                    if panel["visits"] == 150:
                        final[arm] += int(hit)
        if final != {"native": 60, "quarter_exchange": 0, "sector_erasure": 0}:
            raise ValueError("changed-law discrimination")
        recovered.append(final)
    if len(recovered) != 2 or len(pilots["settings"]) != 120:
        raise ValueError("missing lab/setting")
    shots = pilots["shots_per_bank"]
    banks = 0
    for row in pilots["settings"]:
        for name, arm in row["arms"].items():
            expected = 19/27 if name == "reflection" or (name == "smooth" and row["active"]) else 1
            for basis, record in arm.items():
                if any(abs(x-expected)>2e-12 for local in record["probabilities"] for x in local):
                    raise ValueError("incorrect one-port return")
                for counts in record["stations"]:
                    if len(counts) != 2 or any(len(local)!=3 for local in counts):
                        raise ValueError("missing endpoint calibration")
                    if name == "native" and basis in ("Z","F"):
                        if any(v != shots for local in counts for v in local):
                            raise ValueError("native marginal miss")
                        banks += 6
    if banks != 2880 or pilots["deficient_peer_counterexample_joint_return"] != .25:
        raise ValueError("calibration or spectator control")
    error = -math.expm1(math.log(.01/banks)/shots)
    loss = 2*150*9*math.sqrt(4*error)
    if 1-loss <= 5/6 or 2/3+loss >= 5/6:
        raise ValueError("ambiguous address forecast")
    return {"native_and_controls_at_150":recovered, "six_local_pilots_per_setting":6,
            "finite_one_port_banks":banks, "smooth_active_local_return":19/27,
            "deficient_peer_true_pair_return":.25, "sharp_home_lower":1-loss,
            "sharp_host_upper":2/3+loss, "full_credit":"HOLD"}


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
