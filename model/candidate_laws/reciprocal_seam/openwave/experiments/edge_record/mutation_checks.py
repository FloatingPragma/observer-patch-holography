"""Which changed rules stop the two methods of the edge record, and which run to the end.

From the RER root, after edge_record.py and edge_record_kernel.mjs:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/edge_record/mutation_checks.py

`--collider PATH` names the collider checkout (default: the folder large-defect-collider beside the RER checkout).

Each run changes one rule, in memory for method 1 and in a temporary copy for method 2, repeats the computation
without writing its result file and records where it stops. A changed rule that runs to the end is covered by no
check of the two methods; the result file lists it with the counts it returns.
Writes mutation-checks.json beside this file.
"""
from pathlib import Path
import argparse
import importlib.util
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
from contextlib import redirect_stdout

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(RER))
spec = importlib.util.spec_from_file_location("edge_record", HERE / "edge_record.py")
edge = importlib.util.module_from_spec(spec)
spec.loader.exec_module(edge)
area, electric = edge.area, edge.electric
END = "ran to the end"


def attempt(label, apply, undo):
    apply()
    result = {"changed_rule": label}
    try:
        with redirect_stdout(io.StringIO()):
            out = edge.main(write=False)
        result["outcome"] = END
        result["complete_words_at_w_A_w_B_w_C"] = [
            out["home_load_words"][name]["two_ended_words"][edge.COMPLETE] for name in ("w_A", "w_B", "w_C")]
    except SystemExit as stop:
        result["outcome"] = str(stop)
    finally:
        undo()
    print(label, "->", result["outcome"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--collider", default=str(RER.parent / "large-defect-collider"), metavar="PATH")
    collider = Path(parser.parse_args().collider).resolve()

    def patch(module, name, value):
        old = getattr(module, name)
        return (lambda: setattr(module, name, value)), (lambda: setattr(module, name, old))

    results = [attempt("none", lambda: None, lambda: None)]

    results.append(attempt("method 1, preparation: odds 2, 3, 2 in place of 1, 5, 1", *patch(area, "ODDS", (2, 3, 2))))

    seams_of = area.seams_of

    def swapped(nb, rev, rows):
        seams, local = seams_of(nb, rev, rows)
        change = {(1, 25): 36, (1, 3): 9}
        new = [(g[0], g[1], change.get(g[:2], g[2]), g[3]) for g in seams]
        table = [[] for _ in local]
        for g in new:
            table[g[0]].append(g)
            table[g[1]].append(g)
        for row in table:
            row.sort(key=lambda g: g[2])
        return new, table
    results.append(attempt("method 1, Book: owner 1 serves its gateway to 3 first and its gateway to 25 last",
                           *patch(area, "seams_of", swapped)))

    def every_meeting_strict(d, h, rimmap, skel):
        a, b = h[0], h[1]
        strict = d[a] + d[b] == 2          # a pair of singles also counts as strict
        if h in rimmap:
            j, x_in = rimmap[h]
            x_out = b if x_in == a else a
            skel = skel[:j] + ((d[x_in] - d[x_out] or 2) if strict else 0,) + skel[j + 1:]
        if strict:
            d[a] = d[b] = 1
        return skel
    results.append(attempt("method 1, guard: two singles also take the strict branch",
                           *patch(edge, "serve", every_meeting_strict)))

    repair_terms = electric.repair_terms

    def one_coin(left, right, flux=0):
        terms = repair_terms(left, right, flux)
        return terms if len(terms) == 1 else tuple(t for t in terms if t.collar[0] == 0)
    results.append(attempt("method 1, write: the strict branch leaves one coin label",
                           *patch(electric, "repair_terms", one_coin)))

    def flux_free(left, right, flux=0):
        terms = repair_terms(left, right, flux)
        if len(terms) == 1:
            return terms
        return tuple(electric.LinkTerm(t.left, t.right, 0, t.amplitude, t.collar, t.prior_flux) for t in terms)
    results.append(attempt("method 1, write: the strict branch moves no flux",
                           *patch(electric, "repair_terms", flux_free)))

    projections = dict(edge.PROJECTIONS)
    projections[edge.COMPLETE] = lambda r: r if r == edge.QUIET else (r[0], r[1], 0, r[3], r[4])
    results.append(attempt("method 1, reader: both ends drop the coin from the complete record",
                           *patch(edge, "PROJECTIONS", projections)))

    strict_records = edge.strict_records

    def no_outside_coin(load_in, load_out):
        return [(p, inner, outer[:2] + (0,) + outer[3:]) for p, inner, outer in strict_records(load_in, load_out)]
    results.append(attempt("method 1, reader: the outside ends hold no coin",
                           *patch(edge, "strict_records", no_outside_coin)))

    # method 2: one changed rule in a temporary copy of the script
    source = (HERE / "edge_record_kernel.mjs").read_text()
    with tempfile.TemporaryDirectory() as folder:
        shutil.copy(HERE / "edge-record.json", folder)
        mutant = Path(folder) / "edge_record_kernel.mjs"
        for label, old, new in (
                ("method 2, Book: the seams are served in reversed rank order",
                 "const plan = order.map(g =>", "const plan = [...order].reverse().map(g =>"),
                ("method 2, preparation: a single weighs 3",
                 "if (load[i] === 1) w *= 5;", "if (load[i] === 1) w *= 3;"),
                ("method 2, reader: the flux is dropped from the complete record",
                 "[COMPLETE]: r => r,", "[COMPLETE]: r => r.slice(0, 3),")):
            edge.require(source.count(old) == 1, "the rule to change is not unique in method 2: " + label)
            mutant.write_text(source.replace(old, new))
            run = subprocess.run(["node", str(mutant), str(collider)], env={**os.environ, "RER_ROOT": str(RER)},
                                 capture_output=True, text=True)
            lines = [ln for ln in run.stderr.splitlines() if ln.startswith("Error")]
            outcome = END if run.returncode == 0 else (lines[0].strip() if lines else "stopped")
            print(label, "->", outcome[:200])
            results.append({"changed_rule": label, "outcome": outcome[:300]})

    edge.require(results[0]["outcome"] == END, "the unchanged computation does not run to the end")
    out = {"release": area.RELEASE, "seed": area.SEED, "generated_by": "mutation_checks.py",
           "inputs": {"edge_record_py_sha256": area.file_sha(HERE / "edge_record.py"),
                      "edge_record_kernel_mjs_sha256": area.file_sha(HERE / "edge_record_kernel.mjs"),
                      "edge_record_json_sha256": area.file_sha(HERE / "edge-record.json"),
                      "run_manifest_sha256": area.file_sha(area.RUNS / "manifest.json")},
           "changed_rules": len(results) - 1,
           "stopped": sum(r["outcome"] != END for r in results[1:]),
           "ran_to_the_end": [r["changed_rule"] for r in results[1:] if r["outcome"] == END],
           "results": results}
    (HERE / "mutation-checks.json").write_text(area.compact(json.dumps(out, indent=1)) + "\n")
    print("changed rules:", out["changed_rules"], "stopped:", out["stopped"],
          "ran to the end:", out["ran_to_the_end"])


if __name__ == "__main__":
    sys.exit(main())
