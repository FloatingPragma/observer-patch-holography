"""Replay sealed preparations and terminal settings on the selected native kernel.

Only four input draws are overridable. The simulator still executes its own
initialization, settlement, booking, clock, detectors and reciprocal receipts.
Fresh preparations default to the electric release. Historical studies name their archived release explicitly.
The arrays and compiled library are local to one serial experiment.
"""
import ctypes
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys

import numpy as np

CANDIDATE = Path(__file__).resolve().parents[2]
RER = CANDIDATE.parents[2]
sys.path.insert(0, str(RER))
from model.candidate_laws.reciprocal_seam import RELEASE
from model.candidate_laws.reciprocal_seam.coupled.geometry import pilot_geometry, topology

LEGACY_KERNEL_HASH = "c2751a6c879fdcdd7e0c413db530b22a21475b14330233f9d540716eaeb470b1"
LEGACY_RELEASE = "20261201-coupled-v2"

TABLE_HASH = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"

def build_table(folder):
    from model.candidate_laws.reciprocal_seam.coupled.native import calibrated_table
    copyfile(CANDIDATE / "coupled/table-contract.json", Path(folder) / "table-contract.json")
    return calibrated_table(folder)


def replay_source(original):
    sites = {
        "struct Run {": "static const int16_t* settings;\nstruct Run {",
        "unsigned basis=choice(seed,k,1,7);":
            "unsigned basis=choice(seed,k,1,7);\n"
            "            int load=settings[4*i];\n"
            "            if(load>=0) basis=load==0?0:(load==2?6:1);",
        "unsigned trial=choice(seed,k,32,157),blade=choice(seed,k,33,24);":
            "unsigned trial=choice(seed,k,32,157),blade=choice(seed,k,33,24);\n"
            "        if(settings[4*a+1]>=0) trial=settings[4*a+1];\n"
            "        if(settings[4*a+2]>=0) blade=settings[4*a+2];",
        "unsigned sign=choice(seed,k,58,2),copy=choice(seed,k,59,2);":
            "unsigned sign=choice(seed,k,58,2),copy=choice(seed,k,59,2);\n"
            "        if(settings[4*a+3]>=0) sign=settings[4*a+3];",
    }
    for old, new in sites.items():
        if original.count(old) != 1:
            raise ValueError("Registered preparation site changed: " + old)
        original = original.replace(old, new)
    return original + """
extern "C" int replay_preparation(const char* table_path, Id n, Key seed,
                                  const Neighbours* graph, const Byte* reverse,
                                  const Byte* ports, const int16_t* inputs, Byte* rows) try {
    static const Table table(table_path);
    settings = inputs;
    Run run(n, seed, graph, reverse, ports, nullptr, nullptr, rows, table);
    run.initialize();
    run.settle();
    run.acquire();
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << "\\n";
    return 1;
}
"""


class NativePreparation:
    """Native full-sphere runs with implicit keys and all owners reporting."""

    def __init__(self, scratch, table_path, level=2, seed=None, *, release=RELEASE):
        if release not in (LEGACY_RELEASE, RELEASE):
            raise ValueError("Unknown native preparation release")
        self.release = release
        if sha256(table_path.read_bytes()).hexdigest() != TABLE_HASH:
            raise ValueError("Response table differs from the production v2 table")
        producer = CANDIDATE / "coupled"
        pilot = json.loads((producer / "pilot-audit.json").read_text())
        wiring = pilot_geometry()
        graph, reverse, ports, _ = topology(level, wiring["native_root"])
        self.graph, self.reverse, self.ports = graph, reverse, ports
        self.seed = pilot["seed"] if seed is None else seed
        self.table_path = bytes(table_path)
        historical = release == LEGACY_RELEASE
        if historical:
            from model.candidate_laws.reciprocal_seam_history.source import stage_sources
            producer = stage_sources(scratch)
        kernel = producer / "coupled_run.cpp"
        expected = (pilot["full_row_digest"] if historical else
                    json.loads((CANDIDATE / "coupled/electric-audit.json").read_text())["material_rows_sha256"])
        expected_kernel = (LEGACY_KERNEL_HASH if historical else
                           json.loads((CANDIDATE / "coupled/electric-audit.json").read_text())["material_kernel_sha256"])
        self.kernel_hash = sha256(kernel.read_bytes()).hexdigest()
        if self.kernel_hash != expected_kernel:
            raise ValueError("The selected release kernel differs from its receipt")
        source = scratch / f"replay_preparation_{release}.cpp"
        source.write_text(replay_source(kernel.read_text()))
        library_path = scratch / f"replay_preparation_{release}.so"
        subprocess.run(["c++", "-std=c++17", "-O2", "-shared", "-fPIC", "-I", producer,
                        source, "-o", library_path], check=True)
        self.library = ctypes.CDLL(str(library_path))
        self.replay = self.library.replay_preparation
        self.replay.argtypes = [ctypes.c_char_p, ctypes.c_uint32, ctypes.c_uint64,
                                *([ctypes.c_void_p] * 5)]
        self.replay.restype = ctypes.c_int
        self.untreated = self.run({})
        self.untreated_hash = sha256(self.untreated.tobytes()).hexdigest()
        if level == wiring["level"] and self.seed == pilot["seed"]:
            if self.untreated_hash != expected:
                raise ValueError("Untreated full records differ from the deposited pilot")

    def run(self, overrides):
        """Each owner maps to (initial load, trial ID, analyzer ID, collar sign); -1 keeps the draw."""
        owners = len(self.graph)
        inputs = np.full((owners, 4), -1, dtype=np.int16)
        for owner, settings in overrides.items():
            if (not 0 <= owner < owners or len(settings) != 4
                    or any(not -1 <= x <= limit for x, limit in zip(settings, (2, 156, 23, 1)))):
                raise ValueError("Preparation outside the registered input domain")
            inputs[owner] = settings
        rows = np.empty((owners, 48), dtype=np.uint8)
        if self.replay(self.table_path, owners, self.seed, self.graph.ctypes.data,
                       self.reverse.ctypes.data, self.ports.ctypes.data, inputs.ctypes.data,
                       rows.ctypes.data):
            raise RuntimeError("The native sphere replay failed")
        return rows
