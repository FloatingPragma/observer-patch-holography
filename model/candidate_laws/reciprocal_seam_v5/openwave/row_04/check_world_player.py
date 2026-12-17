"""Optional Collider cross-check. From RER, run this module with --ldc CHECKOUT."""

import argparse
import json
import subprocess
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import field_forecast, field_release, field_sites

JS = r"""
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import * as p from './docs/LSS/v5-world-release.js';
const read = name => JSON.parse(readFileSync(
  'docs/LSS/data/reciprocal_seam_v5/world/'+name+'.json','utf8'));
const sky=read('sky'), bank=p.checkArchive(read('replays'),sky);
assert.equal(p.last,24);
const phases=[...p.phases.keys()];
for (const entry of bank.replays) {
  entry.views=[];
  for(let chart=0;chart<4;chart++) for(let who=0;who<7;who++) {
    const field=p.region(entry,sky,who,chart);
    entry.views.push([...field.points,...field.exterior].map(r=>r.xyz));
    for(const b of entry.banks) {
      const rates=phases.map(key=>[false,true].map(copy=>p.release(field,b.partner,key,copy)));
      const fits=Object.fromEntries(Object.entries(b.trials).map(([key,t])=>
        [key,p.forecast(field,b.partner,b.detector,t.slice(0,8).map(n=>n/bank.trials))]));
      if (!who && !chart) { b.rates=rates; b.fits=fits; }
      else { assert.deepEqual(b.rates,rates); assert.deepEqual(b.fits,fits); }
    }
  }
}
console.log(JSON.stringify({bank,phases}));
"""


def gap(actual, expected):
    a, b = np.asarray(actual), np.asarray(expected)
    assert a.shape == b.shape
    error = float(np.max(abs(a - b)))
    assert error < 1e-11, error
    return error


def opening(entry, case, world):
    names = case["keys"] + case["ext"]["keys"]
    assert [r["home"] for r in entry["records"]] == names
    assert case["ranks"] == [entry["rank"]] * 4
    for view, values in zip(world["views"], entry["views"], strict=True):
        assert [view[h] for h in names] == values
    points = {row[0]: row[-1] for row in world["rows"]}
    for i, record in enumerate(entry["records"]):
        site = case if i < len(case["keys"]) else case["ext"]
        k = site["keys"].index(record["home"])
        assert record["point"] == points[record["home"]]
        assert record["counts"] == site["t"][k]
        assert (record["charge"], record["load"]) == (site["q"][k], site["L"][k])
        visits = []
        if site is case:
            for h, t, e in zip(
                case["peers"][i], case["slots"][i], case["E"][i], strict=True
            ):
                visits.append([names.index(h), t, e] if t else None)
        assert visits == record["visits"]


def profile(case, peer, target, launch):
    """Continue the linear fit even when sampling puts it outside the unit ball."""
    z, x, y = launch
    n = len(case["keys"])
    pair = [case["keys"].index(case["tag"]), peer]
    rho = np.zeros((n, n), dtype=complex)
    rho[np.ix_(pair, pair)] = np.array([[1 + z, x - 1j * y], [x + 1j * y, 1 - z]]) / 2
    turns = field_release.gates(case)
    out = [rho[target, target].real]
    for _ in range(24):
        for turn in turns:
            rho = turn @ rho @ turn.conj().T
        out.append(rho[target, target].real)
    return out


def check(ldc):
    player = json.loads(
        subprocess.check_output(["node", "--input-type=module", "-e", JS], cwd=ldc)
    )
    bank, phases = player["bank"], player["phases"]
    assert set(phases) == set(field_forecast.PHASES) | {"mixed"}
    for path in (field_sites.FILE, field_forecast.OUT):
        assert bank["source"][path.name] == sha256(path.read_bytes()).hexdigest()
    inputs = json.loads(field_sites.FILE.read_bytes())
    saved = json.loads(field_forecast.OUT.read_bytes())
    world = field_sites.verify(inputs)
    assert bank["manifest"] == inputs["manifest"] == saved["manifest"]
    assert bank["join"] == inputs["join"] and bank["panel"] == world["panel"]
    assert bank["origins"] == inputs["cohort"]["all"]
    for key in ("seed", "trials", "early", "held"):
        assert bank[key] == saved[key if key in ("seed", "trials") else key + "_lists"]
    frame_error = fit_error = 0.0
    frames = probabilities = forecasts = 0
    for case, entry, source in zip(
        inputs["cases"], bank["replays"], saved["cases"], strict=True
    ):
        opening(entry, case, world)
        names = case["keys"]
        assert source["tag"] == case["tag"]
        for b, row in zip(entry["banks"], source["branches"], strict=True):
            peer, target = b["partner"], b["detector"]
            assert names[peer] == row["neighbour"] and names[target] == row["receiver"]
            for key, pair in zip(phases, b["rates"], strict=True):
                for copied, rates in zip([False, True], pair, strict=True):
                    settings = (
                        (0, np.pi) if key == "mixed" else (field_forecast.PHASES[key],)
                    )
                    truth = np.mean(
                        [
                            field_release.readings(case, t, partner=peer, copied=copied)
                            for t in settings
                        ],
                        axis=0,
                    )
                    frame_error = max(frame_error, gap(rates, truth))
                    frames += len(truth)
                    probabilities += truth.size
            assert b["trials"].keys() == row["rows"].keys()
            for key, sample in row["rows"].items():
                obs = np.r_[np.ravel(sample["early"]), sample["held"]]
                np.testing.assert_array_equal(b["trials"][key], obs * bank["trials"])
                fit = b["fits"][key]
                held = np.array(fit["prediction"])[bank["held"]]
                fit_error = max(
                    fit_error,
                    gap(fit["launch"], sample["launch"]),
                    gap(
                        fit["prediction"], profile(case, peer, target, sample["launch"])
                    ),
                    gap(held, sample["prediction"]),
                )
                forecasts += len(held)
    assert (frames, probabilities, forecasts) == (5100, 16500, 952)
    return {
        "views": 28,
        "frames_per_view": frames,
        "probabilities_per_view": probabilities,
        "forecast_values_per_view": forecasts // len(bank["held"]) * 25,
        "held_per_view": forecasts,
        "max_probability_error": frame_error,
        "max_fit_error": fit_error,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, required=True)
    print(json.dumps(check(parser.parse_args().ldc), indent=2))
