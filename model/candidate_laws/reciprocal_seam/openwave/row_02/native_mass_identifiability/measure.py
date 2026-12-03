"""Check whether the complete booked detector distinguishes a common one-load phase."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from model.experiments.joined_seam.replay import LOADS, charged_write

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[2]
RER = next(parent for parent in HERE.parents if (parent / "Lean").is_dir())
PRODUCER = CANDIDATE / "coupled"


def compiler_run(work, source, variant):
    out = work / variant
    original = work / f"{variant}.py"
    original.write_text(source)
    subprocess.run([sys.executable, "-B", str(original), "--rer", str(RER),
                    "--repair", str(PRODUCER), "--out", str(out)], check=True, stdout=sys.stderr)
    raw = (out / "tables.bin").read_bytes()
    assert raw[:8] == b"RSCPv2\0\0"
    header = 8 + 12**4 + 60**2 + 60 + 120 + 120 * 12
    return raw[:header], np.frombuffer(raw[header:], dtype="<f8"), sha256(raw).hexdigest()


def run():
    write_support = tuple((a, b, c, d) for a in range(len(LOADS)) for b in range(len(LOADS))
                          for (_, _, c, d), value in charged_write(a, b).items() if value != 0)
    assert len(LOADS) == 7 and len(write_support) == 102
    assert all(LOADS[a] + LOADS[b] == LOADS[c] + LOADS[d] for a, b, c, d in write_support)
    compiler = (PRODUCER / "make_tables.py").read_text()
    entry = "        tables.append(np.stack((paired_probability(outward),paired_probability(returned)),axis=-1))"
    assert compiler.count(entry) == 1
    # A chosen unit phase at each of the two recorded cuts. This changes only
    # the amplitudes, not any probability, chart, timing setting or selection.
    phase_version = compiler.replace(entry, "        outward = 1j * outward\n        returned = -returned\n" + entry)
    # Use the production detector function for a within-load phase control.
    # Do not change the table's registered idle arm or train on this readout.
    hook = "    tables=[]; spins=[]"
    assert compiler.count(hook) == 1
    injected = (
        '    idx = [name for name, _ in probe_blades()].index("22-33")\n'
        '    control = np.stack((np.eye(5),np.diag([1,1,1,1j,1j]),1j*np.eye(5)))\n'
        '    (args.out / "readings.json").write_text(json.dumps(paired_probability(control)[:,idx].tolist()))\n'
    )
    base_version = compiler.replace(hook, '    args.out.mkdir(parents=True,exist_ok=True)\n' + injected + hook)
    with TemporaryDirectory(prefix="rs-row2-phase-") as scratch:
        work = Path(scratch)
        base_header, base, base_hash = compiler_run(work, base_version, "base")
        test_header, actual, test_hash = compiler_run(work, phase_version, "phase")
        control = json.loads((work / "base" / "readings.json").read_text())
    assert np.allclose(control, [0.5, 0.3, 0.5], rtol=0, atol=1e-14)
    assert base_header == test_header
    n_held = 120 * 157 * 24 * 2
    n_weak = 120 * 157 * 3 * 3 * 2
    assert base.size == actual.size == n_held + n_weak
    error = np.abs(base - actual)
    assert max(error) < 1e-12
    examples = []
    for energy in (Fraction(3), Fraction(5)):
        # A counterexample about the ratio, not a measurement of the native energy.
        pair = 2 * energy
        scale = 511 / energy
        examples.append({"one_copy_assigned": str(energy), "two_copies_assigned": str(pair),
                         "511_anchor_scale": str(scale), "two_copy_keV": str(scale * pair)})
    return {
        "law": "Reciprocal Seam",
        "scope": "An additive vacuum-referenced energy cannot be selected by the registered fixed-load records; this is not an exclusion of an independent physical inertial readout.",
        "stock_load_counts": list(LOADS),
        "checked_native_write_columns": len(LOADS)**2,
        "checked_nonzero_write_outcomes": len(write_support),
        "max_absolute_error_bound": 1e-12,
        "held_reference_plus_probabilities_compared": n_held,
        "weak_sign_correlations_compared": n_weak,
        "coherent_comparison_control": {"registered_analyzer": "22-33", "idle_p_plus": "1/2",
            "added_weak_only_quarter_phase_p_plus": "3/10", "added_common_quarter_phase_p_plus": "1/2"},
        "compiler_sha256": sha256(compiler.encode()).hexdigest(),
        "anchor_degeneracy_examples": examples,
        "comparison": "Phase injection in a temporary compiler copy leaves the registered simulation unchanged. The control tests a relative phase on the existing detector; it does not commission an absolute sector clock.",
    }, {"base_table_sha256": base_hash, "changed_table_sha256": test_hash,
        "maximum_held_reference_difference": float(max(error[:n_held])),
        "maximum_weak_correlation_difference": float(max(error[n_held:]))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    evidence, numerics = run()
    out = HERE / "result.json"
    if args.write:
        out.write_text(json.dumps(evidence, indent=2) + "\n")
    if args.verify:
        assert evidence == json.loads(out.read_text()), "Receipt differs"
    print(json.dumps(numerics))
    print(f"Verified {evidence['held_reference_plus_probabilities_compared']:,} held-reference probabilities and "
          f"{evidence['weak_sign_correlations_compared']:,} weak-sign correlations.")


if __name__ == "__main__":
    main()
