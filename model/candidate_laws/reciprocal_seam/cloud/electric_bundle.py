"""Build the settling worker from the current RER code and its pinned geometry inputs."""
import argparse
import gzip
from hashlib import file_digest
from pathlib import Path
import tarfile

LAW = Path(__file__).resolve().parents[1]
RER = LAW.parents[2]
SIM = RER.parent/"oph-model-sim"


def bundle(out):
    selections = []
    def add(base, patterns):
        for pattern in patterns:
            matches = sorted(base.glob(pattern))
            if not matches:
                raise FileNotFoundError(base/pattern)
            selections.extend(matches)
    add(LAW, ("__init__.py","runner.py","engine.py","electric.py","electric_archive.py","face_history.py",
              "large_geometry.py","large_native_primary.py","complete_journal.py","level202_observer.*",
              "early_versions.cpp","cloud/electric_campaign.py","cloud/electric_storage.py","cloud/expanded_slice.py",
              "cloud/reader_bands.py","cloud/reader_index.py","coupled/*.py","coupled/*.json","coupled/*.cpp",
              "coupled/*.hpp","coupled/tables.bin.gz","experiments/neutral_current/native_preparation.py",
              "experiments/causal_order/versioned_repair.py","experiments/causal_order/level202_primary.py",
              "runs/replay.py","runs/scheduled.cpp","runs/level*-seed2026120113.npz","runs/level*-observer0.json",
              "runs/level*-observer0-route.txt.gz","runs/level202-central.json","runs/level202-central-route.txt.gz",
              "runs/level202-r3000/level202-central.json","runs/level202-r3000/level202-central-route.txt.gz",
              "refined_patch/run.py","refined_patch/level15.json","refined_patch/level15-route.txt.gz"))
    add(RER,("model/executable_model/carrier.py","model/executable_model/spherical_carrier.py","model/executable_model/symmetry.py",
             "model/executable_model/carriers/*.npz","model/experiments/mamenas_visser_formation/*.py",
             "model/candidate_laws/mamenas_visser/candidate.py"))
    angular = RER/"model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row28_level/level202_gateway"
    add(angular,("check.py","source_rules.py","inputs.json","reference/*.txt"))
    add(SIM,("oph_model_sim/__init__.py","oph_model_sim/bigboard.py","oph_model_sim/boards.py","oph_model_sim/rer.py"))
    for path in list(selections):
        if path.is_relative_to(RER):
            for directory in path.parents:
                if directory == RER:
                    break
                init = directory/"__init__.py"
                if init.is_file():
                    selections.append(init)
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("wb") as file, gzip.GzipFile(fileobj=file,mode="wb",mtime=0,filename="") as compressor:
        with tarfile.open(fileobj=compressor,mode="w|") as archive:
            for path in sorted(set(selections)):
                if not path.is_file():
                    continue
                name = "rer/"+str(path.relative_to(RER)) if path.is_relative_to(RER) else "oph-model-sim/"+str(path.relative_to(SIM))
                entry = archive.gettarinfo(str(path),name)
                entry.uid = entry.gid = entry.mtime = 0
                entry.mode = 0o644
                entry.uname = entry.gname = ""
                with path.open("rb") as source:
                    archive.addfile(entry,source)
    with out.open("rb") as file:
        digest = file_digest(file,"sha256").hexdigest()
    out.with_suffix(".sha256").write_text(digest+"\n")
    return digest


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",type=Path)
    print(bundle(cli.parse_args().output))
