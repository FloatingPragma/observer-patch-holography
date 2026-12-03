"""Record a lineage-label correction for three regenerated AWS receipts before publication."""
import base64
from hashlib import sha256
import json

import boto3

from .electric_publish import SOURCE_ROOT, authenticated_json, params, verify
from .electric_storage import BUCKET, REGION, head
from .. import RELEASE


OLD = ("The two booked material exposures belong to the v2 terminal instrument. "
       "A v3 productive commit or closure seal has no measured accompanying material phase in this release.")
NEW = ("The two booked material exposures use the independent spatial hand in the electric release. "
       "Journal updates and closure seals have no paired material-clock sample.")


def update(client, name, old, value):
    new = json.dumps(value,indent=2,allow_nan=False).encode()+b"\n"
    digest = sha256(new)
    candidate = {"bytes":len(new),"sha256":digest.hexdigest(),"s3_checksum_sha256":base64.b64encode(digest.digest()).decode()}
    target = params(BUCKET,SOURCE_ROOT+name)
    original = head(client,target)
    verify(name,original,old)
    if old == candidate:
        return candidate
    archive = params(BUCKET,f"runs/{RELEASE}/provenance/metadata-before-correction/{old['sha256']}/{name}")
    if head(client,archive) is None:
        client.copy_object(**archive,CopySource={"Bucket":BUCKET,"Key":target["Key"]},
                           IfNoneMatch="*",CopySourceIfMatch=original["ETag"],ChecksumAlgorithm="SHA256")
    verify(name,head(client,archive),old)
    client.put_object(**target,Body=new,ContentLength=len(new),ContentType="application/json",
                      Metadata={"sha256":candidate["sha256"]},ChecksumSHA256=candidate["s3_checksum_sha256"],
                      IfMatch=original["ETag"])
    verify(name,head(client,target),candidate)
    return candidate


def amend_run(client, level):
    if level not in (8,10,13):
        raise ValueError('No clock metadata amendment for this level')
    key = f"level{level}"
    manifest_name = key+'/manifest.json'
    name = key+f"/level{level}-observer0.json"
    manifest, signature = authenticated_json(client,manifest_name)
    receipt, receipt_token = authenticated_json(client,name)
    relation = receipt["clock_readout"]["clock_relation"]
    if relation not in (OLD,NEW):
        raise ValueError(f"Unexpected semantics in {name}")
    if relation == OLD:
        if receipt_token != manifest["files"][name]:
            raise ValueError("Original registered receipt identity differs")
        receipt["clock_readout"]["clock_relation"] = NEW
        update(client,name,receipt_token,receipt)
    _, current = authenticated_json(client,name)
    if manifest["files"][name] != current:
        original = manifest["files"][name]
        if "metadata_correction" in manifest:
            raise ValueError("Ambiguous repeated correction")
        # This validates the prior registered file even after a resumable partial update.
        backup = params(BUCKET,f"runs/{RELEASE}/provenance/metadata-before-correction/{original['sha256']}/{name}")
        verify(name,head(client,backup),original)
        with client.get_object(**backup)["Body"] as archive:
            archived = json.loads(archive.read())
        archived["clock_readout"]["clock_relation"] = NEW
        if archived != receipt:
            raise ValueError("A measured value changed in the documentary correction")
        manifest["metadata_correction"] = {"receipt":name,"original_sha256":original["sha256"],
            "corrected_sha256":current["sha256"],"field":"clock_readout.clock_relation",
            "reason":"The registered acquisition used the flux-traced material detector of this release."}
        manifest["files"][name] = current
        signature = update(client,manifest_name,signature,manifest)
    return signature['sha256']


def amend():
    client = boto3.client("s3",region_name=REGION)
    catalogue, initial = authenticated_json(client,"catalogue.json")
    for level in (8,10,13):
        key = f"level{level}"
        if catalogue['runs'][key]['manifest'] != key+'/manifest.json':
            raise ValueError('Unexpected per-run receipt namespace')
        catalogue['runs'][key]['manifest_sha256'] = amend_run(client,level)
    current = update(client,"catalogue.json",initial,catalogue)
    print(json.dumps({"catalogue_sha256":current["sha256"],"corrected":[catalogue["runs"][f"level{n}"] for n in (8,10,13)]}))


if __name__ == "__main__":
    amend()
