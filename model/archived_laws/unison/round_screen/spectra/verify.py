"""Reconstruct spectra from both delivered inboxes and inventory public recordings."""
from hashlib import sha256
import argparse
import json
from pathlib import Path

import numpy as np

from .. import receive
from .campaign import read, RUNS

RELEASE = "20261218-spectra-v1"
BASE = "https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/" + RELEASE + "/"


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return dict(bytes=path.stat().st_size, sha256=h.hexdigest())


def write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False)+"\n")


def check(folder):
    result = json.loads((folder/'result.json').read_bytes())
    files = {n:digest(folder/n) for n in ['home.json','versions.npz','pass.npz','result.json']}
    if result["files"] != {k:v["sha256"] for k,v in files.items() if k!="result.json"}:
        raise ValueError("file digest")
    log, tape, receipts = receive.both(result["seed"], folder=folder)
    replay = read(log, tape, receipts)
    for k in ("passes","homes","strict","train","initial","final","receipts"):
        if replay[k] != result[k]:
            raise ValueError(k)
    for name in ("rate","close"):
        np.testing.assert_allclose(replay["reports"][name], result["reports"][name],
                                   atol=1e-11, rtol=1e-10)
    for a,b in zip(replay["lines"],result["lines"],strict=True):
        for k in ("degree","ell","channel","modes","valid","flags"):
            if a[k] != b[k]:
                raise ValueError(k)
        for k in ("omega","weight","omega_swap","weight_swap","early","late"):
            np.testing.assert_allclose(a[k],b[k],rtol=1e-7,atol=1e-10)
    return result, files, {k:log[k] for k in ("faces","final_loads","passes","strict_repairs")}


def run(tapes, archive, views):
    entries = {}
    views.mkdir(parents=True,exist_ok=True)
    for level,seed in RUNS:
        key=f"L{level}-{seed}"
        result,files,mesh = check(tapes/key)
        if result["level"]!=level or result["seed"]!=seed:
            raise ValueError(key)
        write(views/key/"home.json",mesh)
        index = dict(law="Unison Arc",release=RELEASE,base=BASE+key+"/",
                     level=level,seed=seed,complete_sphere=True,settled=True,
                     settlement={k:result[k] for k in ("homes","corners","passes","initial","final","strict")},
                     schedule="two legal dispatches compared at each repair pass",
                     detector="positive momentum impulse of 262144 on the first corner of home 0 at active write 1",
                     source="Both sealed inboxes replayed. Rates, closing pins and impulse in delivered packets only.",
                     receipts=result["receipts"],versions=result["versions"],
                     clock="one active home write assigned 5.391247e-44 s. Delivery and seals excluded.",
                     field="Conditional ordered Gaussian two-channel extension on a supplied round chart.",
                     files=files)
        dest=archive/key/"manifest.json"
        write(dest,index)
        entries[key] = dict(manifest=key+"/manifest.json", **digest(dest),
                            record_bytes=sum(v["bytes"] for v in files.values()),
                            passes=result["passes"], strict=result["strict"],
                            accepted=sum(r["valid"] for r in result["lines"]))
        print(key,entries[key]["accepted"], flush=True)
    write(archive/"manifest.json",dict(law="Unison Arc",release=RELEASE,base=BASE,
          kernel="ffcc2590b73eaf3fc0d8cb3f7b0852180a7b5357",
          worker_sha256="b38d662f215abfbc1d8d106ca253b085dd58770f987c9753209c4104ff08cffd",
          runs=entries))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for name in ("tapes","archive","views"):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    run(args.tapes,args.archive,args.views)
