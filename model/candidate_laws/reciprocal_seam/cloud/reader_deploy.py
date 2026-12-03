"""Add the results-only v3 Lambda and its read routes to the existing OPH archive HTTP API."""
import io
import json
from pathlib import Path
import hashlib
from urllib.request import urlopen
from zipfile import ZipFile, ZIP_DEFLATED

import boto3
from botocore.exceptions import ClientError


HERE = Path(__file__).resolve().parent
REGION = "us-east-1"
ACCOUNT = "484819296236"
API = "ka7e2gruk9"
NAME = "oph-reciprocal-seam-v3-observer-reader"
PRIOR = "oph-joined-law-records-v1"
ROLE = f"arn:aws:iam::{ACCOUNT}:role/{PRIOR}-reader"
ROUTES = ("GET /v3", "GET /v3/{run}", "GET /v3/{run}/rows/{id}", "GET /v3/{run}/observers/{id}",
          "GET /v3/{run}/journal/{version}", "GET /v3/{run}/observers/{id}/journal/{version}",
          "GET /v3/{run}/face-field/{tick}")


def missing(call,**kwargs):
    try:
        return call(**kwargs)
    except ClientError as e:
        if e.response["Error"]["Code"] != "ResourceNotFoundException":
            raise
        return None


def check_release():
    prefix = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/"
    with urlopen(prefix+"catalogue.json", timeout=20) as response:
        catalogue = json.load(response)
    expected = {f"level{i}" for i in (1,2,3,4,8,10,13)} | {"level15-patch","level202-r2582","level202-r3000"}
    if set(catalogue["runs"]) != expected or catalogue["release"] != "20261203-electric-seams-v1":
        raise ValueError("Incomplete release catalogue")
    with urlopen(prefix+"supplementary.json", timeout=20) as response:
        extra = json.load(response)
    if (extra["release"] != catalogue["release"] or len(extra["runs"]) != 1
            or any(k in expected or not k.startswith("level202-r") or not k[10:].isdecimal() for k in extra["runs"])):
        raise ValueError("Missing registered larger Level 202 slice")
    for run, entry in {**catalogue["runs"], **extra["runs"]}.items():
        if entry["manifest"] != run+"/manifest.json":
            raise ValueError("Unregistered run manifest")
        with urlopen(prefix+entry["manifest"], timeout=30) as response:
            raw = response.read()
        if hashlib.sha256(raw).hexdigest() != entry["manifest_sha256"]:
            raise ValueError("Run manifest checksum mismatch")
        manifest = json.loads(raw)
        files = manifest["files"]
        if (manifest["run"] != run or manifest["release"] != catalogue["release"]
                or files[run+"/material/electric.i8"]["bytes"] != 8*manifest["owners"]
                or files[run+"/material/rows.u8"]["bytes"] != 48*manifest["owners"]):
            raise ValueError("Material and electric records differ in coverage")
    if catalogue["runs"]["level202-r3000"]["face_field_ticks"] != 3000:
        raise ValueError("Level 202 face experiment is incomplete")


def deploy():
    check_release()
    gateway = boto3.client("apigatewayv2",region_name=REGION)
    functions = boto3.client("lambda",region_name=REGION)
    api = gateway.get_api(ApiId=API)
    if api["Name"] != PRIOR or api["ProtocolType"] != "HTTP" or api["ApiEndpoint"] != f"https://{API}.execute-api.{REGION}.amazonaws.com":
        raise ValueError("Unexpected API Gateway destination")
    out = io.BytesIO()
    with ZipFile(out,"w",ZIP_DEFLATED) as package:
        package.write(HERE/"reader.py","reader.py")
        package.write(HERE.parent/"coupled/coupled_decode.py","coupled_decode.py")
        package.write(HERE.parent/"coupled/row_schema.json","row_schema.json")
    args = {"FunctionName":NAME}
    cfg = missing(functions.get_function_configuration,**args)
    if cfg:
        if cfg["Role"] != ROLE or cfg["Handler"] != "reader.handler":
            raise ValueError("Unexpected reader function configuration")
        functions.update_function_code(**args,ZipFile=out.getvalue())
    else:
        functions.create_function(**args,Runtime="python3.12",Handler="reader.handler",Role=ROLE,Timeout=30,MemorySize=256,
                                  Architectures=["arm64"],Description="Read individual measured or supplied observer records from public v3 OPH datasets",
                                  LoggingConfig={"LogGroup":f"/aws/lambda/{PRIOR}"},Code={"ZipFile":out.getvalue()})
    for step in ("function_active_v2","function_updated_v2"):
        functions.get_waiter(step).wait(**args,WaiterConfig={"Delay":2,"MaxAttempts":60})
    arn = f"arn:aws:lambda:{REGION}:{ACCOUNT}:function:{NAME}"
    integrations = gateway.get_integrations(ApiId=API,MaxResults="100")["Items"]
    integration = next((i for i in integrations if i.get("IntegrationUri")==arn),None)
    if integration is None:
        integration = gateway.create_integration(ApiId=API,IntegrationType="AWS_PROXY",IntegrationMethod="POST",
                                                 IntegrationUri=arn,PayloadFormatVersion="2.0",TimeoutInMillis=28000)
    current = missing(functions.get_policy,**args)
    existing = json.loads(current["Policy"])["Statement"] if current else []
    for sid,path in (("RegisteredV3Catalogue","v3"),("RegisteredV3ObserverRead","v3/*"),("RegisteredV2ObserverRead","v2/*")):
        source = f"arn:aws:execute-api:{REGION}:{ACCOUNT}:{API}/*/GET/"+path
        statement = next((s for s in existing if s["Sid"]==sid),None)
        if statement:
            if statement.get("Condition",{}).get("ArnLike",{}).get("AWS:SourceArn") != source:
                raise ValueError("Unexpected existing permission")
        else:
            functions.add_permission(**args,StatementId=sid,Principal="apigateway.amazonaws.com",
                                     Action="lambda:InvokeFunction",SourceArn=source,SourceAccount=ACCOUNT)
    target = "integrations/"+integration["IntegrationId"]
    routes = {r["RouteKey"]:r["Target"] for r in gateway.get_routes(ApiId=API,MaxResults="100")["Items"]}
    for path in ROUTES:
        if path in routes and routes[path] != target:
            raise ValueError("Another route already occupies "+path)
        if path not in routes:
            gateway.create_route(ApiId=API,RouteKey=path,Target=target)
    prior_arn = f"arn:aws:lambda:{REGION}:{ACCOUNT}:function:oph-reciprocal-seam-coupled-records-v2"
    prior_targets = {"integrations/"+i["IntegrationId"] for i in integrations if i.get("IntegrationUri")==prior_arn}
    for page in gateway.get_paginator("get_routes").paginate(ApiId=API):
        for item in page["Items"]:
            if item["RouteKey"] in {"GET /v2/{run}","GET /v2/{run}/observers/{id}","GET /v2/{run}/rows/{id}"}:
                if item["Target"] not in prior_targets | {target}:
                    raise ValueError("Unrecognized older archive integration")
                if item["Target"] != target:
                    gateway.update_route(ApiId=API, RouteId=item["RouteId"], Target=target)
    print(api["ApiEndpoint"]+"/v3")


if __name__ == "__main__":
    deploy()
