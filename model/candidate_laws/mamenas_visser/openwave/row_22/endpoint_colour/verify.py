"""Independent finite-count decoder for the held endpoint controls."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(record):
    n = record["shots_per_setting"]
    eps = math.sqrt(2 * math.log(2 * 4096 / .01) / n)
    out = {}
    total = 0
    for station, lab in record["stations"].items():
        sharp = []
        plus = []
        minus = []
        vacancy = []
        for role, placements in lab["twist_records"].items():
            assert set(placements) == {f"{d}/{j}" for d in range(6) for j in (0, 1)}
            for bank in placements.values():
                assert len(bank) == 12
                for setting, counts in bank.items():
                    mode, k, q = setting.split("/")
                    assert min(counts) >= 0 and sum(counts) == n
                    assert len(counts) == (8 if mode == "sharp" else 4)
                    # Initial sharp comparison sign, optional sector outcome, final sign.
                    contrast = sum((1 if i < len(counts)//2 else -1) * (-1)**(i%2) * v
                                   for i,v in enumerate(counts))/n
                    angle = int(k)*2*math.pi/3 + (0 if q == "X" else math.pi/2)
                    target = math.cos(angle) if mode == "coherent" else 0
                    assert abs(contrast-target) <= eps
                    total += 1
                    if role == "enrolled_pin" and mode == "sharp":
                        sharp.append(abs(contrast))
                    if mode == "coherent" and q == "Y" and abs(int(k)) == 1:
                        if role == "enrolled_pin":
                            (plus if int(k) == 1 else minus).append(contrast)
                        else:
                            vacancy.append(abs(contrast))
        native = []
        for power, p in lab["native_and_controls"].items():
            for mode, bank in p["quadratures"].items():
                target = (p["native_return"] if mode == "native" else
                          [math.cos(int(power)*2*math.pi/3),
                           (1 if mode == "installed_plus" else -1)*math.sin(int(power)*2*math.pi/3)])
                for i, (yes, no) in enumerate(bank):
                    assert min(yes, no) >= 0 and yes+no == n
                    z = (yes-no)/n
                    assert abs(z-target[i]) <= eps
                    if power == "1" and mode == "native":
                        native.append(z)
                    total += 1
        fusion = lab["fusion_odd_even"]
        assert all(fusion[str(k)][k % 2] == 0 and sum(fusion[str(k)]) == 2**34 for k in range(4))
        assert lab["source_map_error"] < 1e-12
        out[station] = {"max_abs_sharp": max(sharp), "positive_twist_Y_range": [min(plus), max(plus)],
                        "negative_twist_Y_range": [min(minus), max(minus)],
                        "vacancy_min_abs_twist_Y": min(vacancy), "first_native_XY": native}
    assert total == 612 and total <= 4096
    return out


if __name__ == "__main__":
    print(json.dumps(compare(json.loads((HERE / "records.json").read_text())), indent=2))
