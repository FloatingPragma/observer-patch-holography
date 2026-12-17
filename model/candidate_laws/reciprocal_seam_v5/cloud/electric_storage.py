"""Verify every immutable AWS staging object, including multi-part sphere arrays."""
import base64
from hashlib import sha256
import json
from pathlib import Path

import boto3
from botocore.exceptions import ClientError

ACCOUNT = "484819296236"
BUCKET = "oph-lss202-484819296236-us-east-1"
REGION = "us-east-1"
PART_BYTES = 64 * 1024**2


def checksum(raw):
    return base64.b64encode(raw).decode("ascii")


def fingerprint(path):
    full = sha256()
    parts = []
    with Path(path).open("rb") as stream:
        while block := stream.read(PART_BYTES):
            full.update(block)
            parts.append(sha256(block).digest())
    digest = full.hexdigest()
    expected = checksum(full.digest()) if len(parts) < 2 else (
        checksum(sha256(b"".join(parts)).digest()) + "-" + str(len(parts)))
    return digest, expected, parts


def head(client, params):
    try:
        return client.head_object(**params, ChecksumMode="ENABLED")
    except ClientError as error:
        if error.response["ResponseMetadata"]["HTTPStatusCode"] != 404:
            raise
        return None


def upload(client, bucket, key, path):
    path = Path(path)
    size = path.stat().st_size
    sha, wire, parts = fingerprint(path)
    params = dict(Bucket=bucket, Key=key, ExpectedBucketOwner=ACCOUNT)
    try:
        saved = head(client, params)
    except ClientError as error:
        # A worker with GetObject and no ListBucket receives 403 for a missing
        # object. The write below still has the immutable If-None-Match guard.
        if error.response["ResponseMetadata"]["HTTPStatusCode"] != 403:
            raise
        saved = None
    if saved is None:
        metadata = {"sha256": sha}
        content_type = "application/json" if path.suffix == ".json" else "application/octet-stream"
        common = dict(**params, Metadata=metadata, ContentType=content_type)
        with path.open("rb") as stream:
            if len(parts) < 2:
                try:
                    client.put_object(**common, Body=stream, ContentLength=size,
                                      ChecksumSHA256=wire, IfNoneMatch="*")
                except ClientError as error:
                    if error.response["ResponseMetadata"]["HTTPStatusCode"] != 412:
                        raise
            else:
                job = client.create_multipart_upload(**common, ChecksumAlgorithm="SHA256",
                                                     ChecksumType="COMPOSITE")["UploadId"]
                completed = []
                try:
                    for number, part_hash in enumerate(parts, 1):
                        token = checksum(part_hash)
                        result = client.upload_part(**params, UploadId=job, PartNumber=number,
                                                    Body=stream.read(PART_BYTES), ChecksumSHA256=token)
                        if result["ChecksumSHA256"] != token:
                            raise ValueError(f"Unexpected checksum on {key} part {number}")
                        completed.append({"PartNumber": number, "ETag": result["ETag"],
                                          "ChecksumSHA256": token})
                    client.complete_multipart_upload(**params, UploadId=job, IfNoneMatch="*",
                                                     MultipartUpload={"Parts": completed})
                except ClientError as error:
                    client.abort_multipart_upload(**params, UploadId=job)
                    if error.response["ResponseMetadata"]["HTTPStatusCode"] != 412:
                        raise
                except BaseException:
                    client.abort_multipart_upload(**params, UploadId=job)
                    raise
        saved = head(client, params)
    if (not saved or saved["ContentLength"] != size or saved.get("ChecksumSHA256") != wire
            or saved.get("Metadata", {}).get("sha256") != sha):
        raise ValueError(f"Staging object differs from the authenticated input: {key}")
    return {"bytes": size, "sha256": sha, "s3_checksum_sha256": wire}


def write_json(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix + ".partial")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)
