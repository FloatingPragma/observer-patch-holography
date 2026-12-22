"""Replay the measured-premise supplement on its law-specific Git release."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[5]
OW=Path("model/candidate_laws/mamenas_visser/openwave")
PREFIX=".".join(OW.parts)
ENV={**os.environ,"OPENBLAS_NUM_THREADS":"1","VECLIB_MAXIMUM_THREADS":"1",
     "OMP_NUM_THREADS":"1","PYTHONDONTWRITEBYTECODE":"1","PYTHONHASHSEED":"0"}
STUDIES=("row_09/recoil_endpoint","row_22/native_twist","row_30/autonomous_modes",
         "row_30/polarized_front","row_30/record_boundary")
PRODUCERS=(("row_09.recoil_endpoint.portability.replay",),("row_09.recoil_endpoint.chart",),
           ("row_22.native_twist",),("row_22.native_twist.cut_pins",),
           ("row_30.autonomous_modes.portability.replay",),("row_30.polarized_front","--check"),
           ("row_30.polarized_front.accessible","--check"),("row_30.record_boundary","--check"))
PROOFS=("row_09/recoil_endpoint/Recoil.lean","row_22/native_twist/CentreTwist.lean",
        "row_30/autonomous_modes/AutonomousModes.lean","row_30/polarized_front/FrontRecords.lean")


def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def hashes():
    seen=set()
    for line in (HERE/"MANIFEST.sha256").read_text().splitlines():
        wanted,name=line.split("  ",1)
        p=(ROOT/name).resolve()
        if p in seen or not p.is_relative_to(ROOT) or digest(p)!=wanted:
            raise ValueError(f"Source mismatch or duplicate: {name}")
        seen.add(p)
    print(f"Verified {len(seen)} source hashes",flush=True)


def call(args,cwd=ROOT):
    cmd=list(map(str,args))
    print("+"," ".join(cmd),flush=True)
    subprocess.run(cmd,cwd=cwd,env=ENV,check=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--hashes-only",action="store_true")
    mode.add_argument("--repo-checks",action="store_true",help="check integrated reports, all law tests and Lean proofs")
    flags=parser.parse_args()
    hashes()
    if flags.hashes_only:
        return
    py=[sys.executable,"-B","-W","error"]
    author_scripts = ("m10_6_7_observers.py", "m10_8_matter_wave.py", "m10_6_8_observer_followup.py")
    for script in author_scripts:
        call([*py,"-I",HERE / "platform/scripts" / script])
    for name,*args in PRODUCERS:
        call([*py,"-m",PREFIX+"."+name,*args])
    for study in ("row_09.recoil_endpoint", "row_30.autonomous_modes"):
        call([*py,"-m",PREFIX+"."+study+".portability.replay","--native"])
    for label in ("row_09/recoil_endpoint/verify.py","row_22/native_twist/verify.py",
                  "row_30/polarized_front/archive_components/verify.py"):
        call([*py,"-I",OW/label])
    call([*py,"-m",PREFIX+".row_22.native_twist.review"])
    call([*py,"-m",PREFIX+".row_30.polarized_front.archive_components.observers"])
    if flags.repo_checks:
        for name,expected in json.loads((HERE/"INTEGRATION.json").read_bytes())["files"].items():
            if digest(ROOT/name)!=expected:
                raise ValueError(f"Integrated publication file differs: {name}")
        for args in (["-m","model","evaluate","--check"],["tools/check_private_links.py"],
                     ["tools/check_docs_policy.py"]):
            call([*py,*args])
        for proof in PROOFS:
            call(["lake","env","lean","-j1","-DwarningAsError=true",Path("..")/OW/proof],ROOT/"Lean")
        tests=[OW,Path("openwave/mamenas_visser")]
    else:
        tests=[OW/s for s in STUDIES]
    call([sys.executable,"-B","-m","pytest","-q","-p","no:cacheprovider",*tests])


if __name__=="__main__":
    main()
