"""Compare the portable simulator's actual JavaScript with all archived terminal laws."""

import json
import shutil
import subprocess

import numpy as np
import pytest

from .build_simulator import DATA_TAG, HERE, PAGE, inputs, replace_inputs


def test_embedded_original_source_and_all_clocks():
    page = PAGE.read_text(encoding="utf-8")
    data = inputs()
    assert replace_inputs(page, data) == page
    assert len(data["clocks"]) == 17 and sum(clock is None for _, clock in data["clocks"]) == 1
    assert [entry["column"] for entry in data["launches"]] == [14, 15]
    assert data["fairOperations"] == 631 and data["retryCap"] == 96


def test_browser_laws_and_original_start_accounting():
    node = shutil.which("node")
    if node is None:
        pytest.skip("Node.js is required to execute the browser's JavaScript")
    page = PAGE.read_text(encoding="utf-8")
    engine = page.split('<script id="model-engine">', 1)[1].split("</script>", 1)[0]
    data = page.split(DATA_TAG, 1)[1].split("</script>", 1)[0]
    program = engine + "\nconst data = " + data + ";\n" + r"""
const read = makeExperiment(data);
const arms = ["native_coherent","dephased_at_release","classical_swaps_same_graph","one_tip_phase_flipped"];
const banks = [];
for (const [strength, calibration] of data.clocks) {
    for (const launch of data.launches) {
        for (const time of data.appointments) {
            for (const arm of arms) {
                const bank = read(strength, launch.column, time, arm);
                if (!calibration) {
                    if (bank !== null) throw new Error("Unresolved clock produced a reading");
                } else {
                    banks.push(bank);
                }
            }
        }
    }
}
const allMiss = drawCohort(banks[0], 4, data, () => 0);
const allHit = drawCohort([0,0,0,0,0,0,0,1,0], 7, data, () => 0xffffffff);
if (allMiss.at(-1) !== 4 || allHit[7] !== 7) throw new Error("Lost an original start");
console.log(JSON.stringify(banks));
"""
    proc = subprocess.run(
        [node, "-"], input=program, text=True, capture_output=True, check=True, timeout=60
    )
    actual = np.asarray(json.loads(proc.stdout))
    archived = json.loads((HERE / "provenance/terminal.json").read_bytes())
    expected = [
        law
        for clock in archived["launches"]
        for launch in clock.get("launches", [])
        for appointment in launch["terminal_appointments"]
        for law in appointment["complete_probability_banks"].values()
    ]
    assert actual.shape == (32 * 5 * 4, 9)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-9)
    np.testing.assert_allclose(actual.sum(axis=1), 1, rtol=0, atol=2e-9)
    assert np.all(actual >= 0)
    np.testing.assert_array_equal(actual[:, -1], [expected[0][-1]] * len(expected))
