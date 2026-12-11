"""Expose two observers' predictions from the Level 8 held bank, before and after delivery."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def choose(weights, seed):
    n = int.from_bytes(hashlib.sha256(seed.encode()).digest()[:4], "big")
    position = n * sum(weights) / 2**32
    for i, weight in enumerate(weights):
        if position < weight:
            return i
        position -= weight
    raise ValueError("Empty trial distribution")


def trials(bank, meter, design, outcomes):
    groups = bank["groups"]
    first = [sum(g["exact"]) for g in groups]
    records, counts = [], [[0] * len(outcomes) for _ in groups]
    digest = hashlib.sha256()
    for trial in range(design["trials_per_meter"]):
        seed = f"{design['seed']}/{meter}/{trial}"
        i = choose(first, seed + "/first")
        g = groups[i]
        j = choose(g["exact"], seed + "/second")
        row = [trial, g["flux"], -g["flux"], g["owner"], outcomes[j]]
        digest.update((json.dumps(row, separators=(",", ":")) + "\n").encode())
        records.append(row)
        counts[i][j] += 1
    require(digest.hexdigest() == bank["records_sha256"] and counts == bank["counts"]
            and records[:4] == bank["example_records"], "Held trial replay differs")
    return records


def views(flux, owner, c, a):
    a_view = f"A_flux={flux}"
    c_view = "no_first_flag"
    if owner is not None:
        a_view += f",A_charged={int(owner == a)}"
        c_view = f"C_charged={int(owner == c)}"
    return a_view, c_view


def panel(bank, meter, design, outcomes, forecast):
    c, a, _, _ = design["owners_C_A_B_D"]
    records = trials(bank, meter, design, outcomes)
    laws = defaultdict(lambda: [Fraction(0)] * len(outcomes))
    for g in bank["groups"]:
        row, = [r for r in forecast["rows"][meter] if r["first_middle_flux_at_A_thirds"] == g["flux"]
                and r.get("first_charge_owner") == g["owner"]]
        exact = list(map(Fraction, row["later_joint_probabilities"]["phase_reversal_at_A"]))
        require(list(map(float, exact)) == g["exact"], "Independent law differs")
        av, cv = views(g["flux"], g["owner"], c, a)
        for key in (("A_before", av), ("C_before", cv), ("both_after", av + ";" + cv)):
            laws[key] = [x + y for x, y in zip(laws[key], exact, strict=True)]

    # Commissioned reciprocal exchange after the first read. The identity of a
    # message is the held bank (fixed by this call) together with its trial.
    a_messages, c_messages = {}, {}
    for trial, flux, reciprocal, owner, _ in records:
        require(flux == -reciprocal, "Endpoint flux records disagree")
        av, cv = views(flux, owner, c, a)
        a_messages[trial], c_messages[trial] = (trial, av), (trial, cv)
    counts = defaultdict(lambda: [0] * len(outcomes))
    wrong_zeros = 0
    for trial, _, _, _, sign in records:
        a_id, av = a_messages[trial]
        c_id, cv = c_messages[trial]
        require(a_id == c_id == trial, "Cross-trial delivery")
        j = outcomes.index(sign)
        for key in (("A_before", av), ("C_before", cv), ("both_after", av + ";" + cv)):
            require(laws[key][j] > 0, "Observed a forbidden shared-record outcome")
            counts[key][j] += 1
        # Deliberately mispair the first A records with the next trial's
        # terminal record, while preserving both full marginal histograms.
        shuffled = a_messages[(trial + 1) % len(records)][1]
        wrong_zeros += laws["A_before", shuffled][j] == 0
    require(wrong_zeros > 0, "Wrong trial identities escaped the sign control")

    # Discard the newly received message in each owner's copy of the common
    # ledger. This must recover its own earlier joint law and all its counts.
    for (stage, key), row in list(laws.items()):
        if stage == "both_after":
            continue
        index = 0 if stage == "A_before" else 1
        matches = [tag for tag in laws
                   if tag[0] == "both_after" and tag[1].split(";")[index] == key]
        require([sum(laws[tag][j] for tag in matches) for j in range(len(outcomes))] == row
                and [sum(counts[tag][j] for tag in matches) for j in range(len(outcomes))]
                == counts[stage, key], "Shared history failed to recover an observer's earlier records")

    output = defaultdict(dict)
    for (observer, key), row in laws.items():
        weight = sum(row)
        output[observer][key] = {
            "probability_of_available_records": str(weight),
            "conditional_forecast": [str(x / weight) for x in row],
            "held_counts": counts[observer, key],
        }
    for observer, rows in output.items():
        require(sum(Fraction(row["probability_of_available_records"]) for row in rows.values()) == 1
                and sum(sum(row["held_counts"]) for row in rows.values()) == len(records),
                f"Incomplete partition at {observer}")
    return {"records_sha256": bank["records_sha256"], "views": output,
            "cyclic_mispair_forbidden_readings": wrong_zeros}


def replay():
    protocol = (HERE / "protocol.json").read_bytes()
    receipt = json.loads((HERE / "receipt.json").read_text())
    require(hashlib.sha256(protocol).hexdigest() == receipt["protocol_sha256"], "Protocol changed")
    design = json.loads(protocol)["held_bank"]
    archive = json.loads((HERE / "native-readout.json").read_text())
    source = archive["original_archive"][design["run"]]
    require(source["manifest_sha256"] == design["manifest_sha256"], "Archive manifest mismatch")
    forecast = archive["exact_and_table"]["conditional_router_then_terminal_forecast"]
    header = receipt["held_terminal"]
    outcomes = header["second_outcomes"]
    require(design["owners_C_A_B_D"] == forecast["site_order_CABD"]
            and outcomes == forecast["second_outcomes_in_order"]
            and header["trials_per_meter"] == design["trials_per_meter"], "Record headers differ")
    return {
        "source": {"run": design["run"], "manifest_sha256": design["manifest_sha256"],
                   "owners_C_A_B_D": design["owners_C_A_B_D"], "outcomes": outcomes},
        "delivery": "Commissioned matched history. A knows its first flux; in the fine arm A and C "
                    "each know their own charge-present bit. They deliver these readings across C-A, "
                    "keyed by bank and original trial. They predict the later terminal reading "
                    "before opening it, given their newly shared records. No flight time is assigned.",
        "banks": {meter: panel(bank, meter, design, outcomes, forecast)
                  for meter, bank in header["banks"].items()},
    }


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
