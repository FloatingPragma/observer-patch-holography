"""Add the results-only v3 Lambda and its read routes to the existing OPH archive HTTP API."""
import io
import json
from pathlib import Path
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
          "GET /v3/{run}/journal/{version}", "GET /v3/{run}/observers/{id}/journal/{version}")


def missing(call,**kwargs):
    try:
        return call(**kwargs)
    except ClientError as e:
        if e.response["Error"]["Code"] != "ResourceNotFoundException":
            raise
        return None


def deploy():
    gateway = boto3.client("apigatewayv2",region_name=REGION)
    functions = boto3.client("lambda",region_name=REGION)
    api = gateway.get_api(ApiId=API)
    if api["Name"] != PRIOR or api["ProtocolType"] != "HTTP" or api["ApiEndpoint"] != f"https://{API}.execute-api.{REGION}.amazonaws.com":
        raise ValueError("Unexpected API Gateway destination")
    out = io.BytesIO()
    with ZipFile(out,"w",ZIP_DEFLATED) as package:
        package.write(HERE/"reader.py","reader.py")
        package.write(HERE.parents[1]/"coupled/coupled_decode.py","coupled_decode.py")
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
    for sid,path in (("RegisteredV3Catalogue","v3"),("RegisteredV3ObserverRead","v3/*")):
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
    print(api["ApiEndpoint"]+"/v3")


if __name__ == "__main__":
    deploy()
