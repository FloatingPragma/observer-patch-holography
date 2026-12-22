"""Read the original two-face terminal banks using only Python's standard library."""
import gzip
import hashlib
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
HANDS = (0, 1, -1)


def signed(bins, length, words, local, measure):
    plane = length*3*words
    stats = []
    for hand in (1, 2):
        total = numerator = 0
        for word in range(words):
            for s in range(length):
                if local == "return" and s != 0:
                    continue
                base = 1 + plane*hand + 3*(length*word+s)
                for f in range(3):
                    value = bins[base+f]
                    total += value
                    numerator += value*HANDS[s if measure=="source" else f]
        if total == 0:
            raise ValueError("empty conditional source bank")
        radius = math.sqrt(2*math.log(2*4096/.01)/total)
        stats.append((numerator/total,radius))
    return stats[0][0]-stats[1][0], stats[0][1]+stats[1][1]


def check():
    receipt = json.loads((HERE/"RECEIPT.json").read_bytes())
    raw = gzip.decompress((HERE/"counts.json.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != receipt["raw_sha256"]:
        raise ValueError("changed raw banks")
    banks = json.loads(raw)
    expected = {
        "native/boundary_2/remote": ("receiver",-1/6), "native/boundary_2/return":("receiver",0),
        "native/boundary_then_receiver/remote": ("receiver",0),
        "native/boundary_then_source/remote":("receiver",-1/6),
        "native/source_1/sender":("source",0), "native/source_6/sender":("source",0),
        "phase_erased/boundary_2/remote":("receiver",0),
        "weak/source_1/sender":("source",1.486918546),
    }
    if len(banks) != 96 or any(sum(row) != 2**24 for row in banks.values()):
        raise ValueError("incomplete original denominators")
    readings = {}
    for key, (meter, theory) in expected.items():
        arm, schedule, condition = key.split("/")
        words = 2**len(receipt["schedules"][schedule])
        is_return = condition == "return"
        values = []
        for station in (0,1):
            bins = banks[f"{arm}/{schedule}/{station}/{int(is_return)}"]
            length = 2 if is_return else 3
            if len(bins) != 1+3*words*length*3:
                raise ValueError("wrong terminal bank length")
            estimate, err = signed(bins, length, words, condition, meter)
            if abs(estimate-theory)>err or (theory and abs(estimate)<=err):
                raise ValueError(f"unexpected {key} reading")
            values.append({"estimate":round(estimate,6),"radius":round(err,6)})
        readings[key] = values
    return {"two_wire_receiver_contrast":-1/6, "conditioned_on_exact_source_return":0,
            "single_source_face_contact_contrast":0, "complete_terminal_banks":len(banks),
            "two_labs":readings,"full_credit":"HOLD"}


if __name__ == "__main__":
    print(json.dumps(check(),indent=2))
