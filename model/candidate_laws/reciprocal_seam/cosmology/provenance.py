"""Connect each published run to the two source files in the released scientific bundle."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path
from urllib.request import urlopen

RELEASE = "20261203-electric-seams-v1"
PUBLIC = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/"
API = "https://ka7e2gruk9.execute-api.us-east-1.amazonaws.com/v3"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def verify(archive, public):
    def read(path):
        data = (archive / path).read_bytes()
        if public:
            with urlopen(PUBLIC + path, timeout=60) as remote:
                if sha256(remote.read()) != sha256(data):
                    raise ValueError(f"Published bytes differ for {path}")
        return data

    sources = json.loads(read("sources.json"))
    bundle = "source/native-scientific-source.tar.gz"
    if sources["release"] != RELEASE or sha256(read(bundle)) != sources["sources"][bundle]["sha256"]:
        raise ValueError("Scientific source bundle differs from release register")
    with tarfile.open(archive / bundle) as source:
        kernel = {}
        for key, file in (("native", "coupled_run.cpp"), ("electric", "electric_run.cpp")):
            path = "rer/model/candidate_laws/reciprocal_seam/coupled/" + file
            kernel[key + "_kernel_sha256"] = sha256(source.extractfile(path).read())
    catalogue = {}
    for register in ("catalogue.json", "supplementary.json"):
        records = json.loads(read(register))
        if records["release"] != RELEASE or catalogue.keys() & records["runs"].keys():
            raise ValueError(f"Unexpected catalogue membership in {register}")
        catalogue.update(records["runs"])
    if public:
        with urlopen(API, timeout=60) as response:
            coverage = json.load(response)
        if coverage["release"] != RELEASE or {r["id"] for r in coverage["runs"]} != set(catalogue):
            raise ValueError("API run list differs from the download registers")

    runs = {}
    for run, entry in catalogue.items():
        data = read(entry["manifest"])
        manifest = json.loads(data)
        if (sha256(data) != entry["manifest_sha256"] or manifest["run"] != run
                or manifest["release"] != RELEASE or any(manifest[k] != v for k, v in kernel.items())
                or not manifest["electric_sha256"]):
            raise ValueError(f"Run identity mismatch for {run}")
        runs[run] = {"manifest": entry["manifest"], "manifest_sha256": sha256(data),
                     "seed": manifest["seed"], "electric_sha256": manifest["electric_sha256"]}
    return {"release": RELEASE, "source_bundle_sha256": sources["sources"][bundle]["sha256"],
            **kernel, "runs": runs, "local_bytes_matched_public_manifests_and_source": public}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--public", action="store_true", help="Compare source, manifests and API coverage online")
    args = parser.parse_args()
    print(json.dumps(verify(args.archive, args.public), indent=2))
