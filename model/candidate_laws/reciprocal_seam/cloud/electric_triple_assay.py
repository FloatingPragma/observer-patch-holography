"""Attest the exact finite face census, independent reverse walk and identified response controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import boto3
from cryptography.hazmat.primitives import serialization

from .. import RELEASE
from .electric_discovery import KEY, KEY_SHA, RUNS, digest
from .electric_publish import SOURCE_ROOT, authenticated_json, params, promote
from .electric_storage import BUCKET, REGION, upload, write_json


def sign_assay(client, scratch, run, discovered, doc_sha, sources, files, *, publish=False):
    if run not in RUNS or discovered["schema"]!="oph.reciprocal-seam.ldc.discovery.v1" or not discovered["complete_reporting_core"]:
        raise ValueError("Expected a signed, complete native discovery")
    root=f"audits/{run}-defect-catalogue/assays/"
    names={"census":run+".json","verification":run+"-verification.json","discriminator":"discriminator.json"}
    if root+"nested-catalogue-observers.json" in files:
        names["nested_catalogue_observers"]="nested-catalogue-observers.json"
    products={kind:{"path":root+name,"sha256":files[root+name]["sha256"]} for kind,name in names.items()}
    seen={}
    for kind, item in products.items():
        seen[kind],_=authenticated_json(client,item["path"],item["sha256"])
    census,check,observations=seen["census"],seen["verification"],seen["discriminator"]
    cat_sha=discovered["products"]["catalogue"]["sha256"]
    if (census["run"]!=run or census["release"]!=RELEASE or census["registry_sha256"]!=discovered["native_manifest_sha256"]
            or census["catalogue_sha256"]!=cat_sha or census["audit_sha256"]!=discovered["products"]["independent_audit"]["sha256"]
            or census["reporting_owners"]!=discovered["reporting_owners"] or census["buffered_owners"]!=discovered["buffered_owners"]
            or check["census_sha256"]!=products["census"]["sha256"] or check["run"]!=run
            or not all(check[k] for k in ("occupied_faces_exactly_match","three_mark_primary_flux_census_matches","all_three_occurrences_read"))
            or len(observations)!=1 or observations[0]["catalogue_sha256"]!=cat_sha or observations[0]["run"]!=run
            or census["reader_sha256"]!=sources["measure.py"] or check["independent_reader_sha256"]!=sources["verify.py"]):
        raise ValueError("The native three-mark census or independent controls fail to bind the discovered preparation")
    if "nested_catalogue_observers" in seen:
        nested=seen["nested_catalogue_observers"]
        if (nested["catalogues"][run]!=cat_sha or nested["native_manifests"][run]!=discovered["native_manifest_sha256"]
                or nested["counts"]["common_footprints"]<=0 or not nested["same_native_address_base"]):
            raise ValueError("Native catalogue overlap differs from the observed cut")
    public=KEY.read_bytes()
    if sha256(public).hexdigest()!=KEY_SHA:
        raise ValueError("Invalid verification key")
    index={"schema":"oph.reciprocal-seam.ldc.lepton-triple-observations.v1","run":run,"release":RELEASE,
           "native_manifest_sha256":discovered["native_manifest_sha256"],"discovery_sha256":doc_sha,"catalogue_sha256":cat_sha,
           "products":products,"files":dict(sorted(files.items())),"source_sha256":sources,
           "signature":{"algorithm":"Ed25519","path":root+"lepton-triple.ed25519","public_key":discovered["signature"]["public_key"],
                        "public_key_pem_sha256":KEY_SHA,"input":"exact downloaded lepton-triple.json bytes"}}
    local=scratch/(run+"-signed-triple-assay")
    local.mkdir(exist_ok=True,parents=True)
    doc=local/"lepton-triple.json";sig=local/"lepton-triple.ed25519"
    write_json(doc,index)
    key=serialization.load_pem_private_key((scratch/"audit-signing-key.pem").read_bytes(),password=None)
    signature=key.sign(doc.read_bytes())
    serialization.load_pem_public_key(public).verify(signature,doc.read_bytes())
    sig.write_bytes(signature)
    bindings={root+p.name:upload(client,BUCKET,SOURCE_ROOT+root+p.name,p) for p in (sig,doc)}
    if publish:
        for name,spec in {**files,**bindings}.items():
            promote(client,name,spec)
    return bindings


def local_assay(scratch,run,source,overlap,*,publish=False):
    client=boto3.client("s3",region_name=REGION)
    scope=f"audits/{run}-defect-catalogue/"
    discovered,token=authenticated_json(client,scope+"discovery.json")
    key=serialization.load_pem_public_key(KEY.read_bytes())
    with client.get_object(**params(BUCKET,SOURCE_ROOT+scope+"discovery.ed25519"))["Body"] as body:
        signature=body.read()
    with client.get_object(**params(BUCKET,SOURCE_ROOT+scope+"discovery.json"))["Body"] as body:
        key.verify(signature,body.read())
    inputs={run+".json":source/(run+".json"),run+"-verification.json":source/(run+"-verification.json"),
            "discriminator.json":source/(run+"-discriminator.json"),"nested-catalogue-observers.json":overlap}
    operators={name:digest(source/name) for name in ("measure.py","verify.py","discriminator.py")}
    for name in operators:
        inputs["replay/"+name]=source/name
    files={}
    for suffix,path in inputs.items():
        name=scope+"assays/"+suffix
        files[name]=upload(client,BUCKET,SOURCE_ROOT+name,path)
    out=sign_assay(client,scratch,run,discovered,token["sha256"],operators,files,publish=publish)
    print(json.dumps({"run":run,"discovery_sha256":token["sha256"],"assay_sha256":out[scope+"assays/lepton-triple.json"]["sha256"]}),flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("run")
    for name in ("scratch","source","overlap"):
        cli.add_argument(name,type=Path)
    cli.add_argument("--publish",action="store_true")
    args=cli.parse_args()
    local_assay(args.scratch,args.run,args.source,args.overlap,publish=args.publish)
