"""Read the sealed outcomes without importing the model or its sampling code."""

import gzip
import json
from pathlib import Path


def verify():
    receipt = Path(__file__).with_name("records.json.gz")
    payload = json.loads(gzip.decompress(receipt.read_bytes()))
    trials = payload["starts_per_bank"]
    checked = 0
    for chart in payload["charts"].values():
        energies = chart["standing_energies"]
        modes = chart["neutral_mode_energies"]
        for name, result in chart.items():
            if name.count("/") != 2:
                continue
            _, _, arm = name.split("/")
            tag_start, order, augmented = payload["arms"][arm]
            assert all(sum(bank) == trials for bank in result["counts"])
            assert abs(sum(result["probability"]) - 1) < 1e-8
            joint = []
            for history, out_a, out_b, contact, near, far in result["words"]:
                slots = [0, 0]
                for i, (socket, flag, tag, mode) in enumerate(history):
                    if order[i] == -1:
                        assert socket == 1 and flag == "P" and mode == slots[1]
                    else:
                        assert socket == order[i]
                        assert flag == "K" or (flag == "R" and i == len(history) - 1)
                    slots[socket] = mode
                    assert abs(energies[tag] + sum(modes[j] for j in slots) - energies[tag_start]) < 3e-11
                assert (slots[0], slots[1]) == (out_a, out_b)
                if history[-1][1] != "R" and history[-1][2] == 1:
                    assert near[1] + near[2] == out_a and far[1] + far[2] == out_b
                else:
                    assert all(r[1:] == [0, 0] for r in (near, far))
                assert contact[2] == contact[5] == 0
                joint.append(bool(near[1] and far[1]))
                if not augmented or tag_start == 1:
                    assert max(slots) == 0
                if tag_start == 2:
                    assert not all(slots)
                checked += 1
            p_joint = sum(p for p, hit in zip(result["probability"], joint, strict=True) if hit)
            expected, *banks = result["events"]["two_guides"]
            assert abs(p_joint - expected) < 1e-8
            assert banks == [
                sum(n for n, hit in zip(bank, joint, strict=True) if hit) for bank in result["counts"]
            ]
            assert (p_joint > 0) == (arm in ("upper", "upper_reverse"))
    return checked


if __name__ == "__main__":
    print(f"Independently verified {verify()} complete addressed booking words.")
