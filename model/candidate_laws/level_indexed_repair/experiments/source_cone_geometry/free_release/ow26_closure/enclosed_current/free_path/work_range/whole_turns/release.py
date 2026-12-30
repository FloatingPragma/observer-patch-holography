"""Acquire the held signals and the half-unit source redistribution."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE / "acquire.py"))


def main():
    plan = json.loads((HERE / "forecast.json").read_text())
    result = {}
    for label, spec in plan.items():
        level = int(label.split("/")[0])
        sites = spec["sites"]
        half = spec["period"] // 2
        doses = {n: spec["runs"][n]["dose"] for n in ("blank", "central", "surround")}
        doses["midpoint"] = [3 * (spec["period"] - half), half, half, half]
        doses["one"] = [1, 0, 0, 0]
        for seed in (1477, 2026):
            reverse = seed == 2026
            ready, _, _ = NATIVE["opening"](level, seed, spec)
            taken = {}
            for name, dose in doses.items():
                current, source = NATIVE["pay"](
                    ready, sites, dict(zip(sites[:4], dose, strict=True)), reverse
                )
                pulses = {}
                for buyer in sites[:4] + spec["witnesses"]:
                    _, pulses[str(buyer)] = NATIVE["pay"](
                        current, sites, {buyer: 1}, reverse
                    )
                taken[name] = {"source": source, "pulses": pulses}
            result[f"{label}/{seed}"] = taken
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "pulses.json.gz"
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    elif sys.argv[1:]:
        raise SystemExit("Use --record only for an initial acquisition.")
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced the five preparation arms and seven pulses on each opening.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
