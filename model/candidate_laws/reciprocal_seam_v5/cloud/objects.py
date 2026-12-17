"""Read, verify and copy published objects between the staging and the public bucket."""

import base64
import json
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

from .archive import JOB, PREFIX
from .electric_storage import ACCOUNT, BUCKET, PART_BYTES, head

PUBLIC = "oph-model-sim-universe-20261123"
SOURCE = f"runs/{JOB}/results/"


def params(bucket, key):
    return {"Bucket": bucket, "Key": key, "ExpectedBucketOwner": ACCOUNT}


def verify(key, saved, spec):
    if (
        not saved
        or saved["ContentLength"] != spec["bytes"]
        or saved.get("ChecksumSHA256") != spec["s3_checksum_sha256"]
        or saved["Metadata"].get("sha256") != spec["sha256"]
    ):
        raise ValueError("Object fails S3 checksum, length or source digest: " + key)


def authenticated_json(client, key, expected=None):
    """One staged document with its length, digest and checksum."""
    saved = client.get_object(**params(BUCKET, SOURCE + key), ChecksumMode="ENABLED")
    with saved["Body"] as body:
        data = body.read()
    digest = sha256(data)
    spec = {
        "bytes": len(data),
        "sha256": digest.hexdigest(),
        "s3_checksum_sha256": base64.b64encode(digest.digest()).decode(),
    }
    verify(key, saved, spec)
    if expected is not None and expected != spec["sha256"]:
        raise ValueError("Catalogued manifest digest differs: " + key)
    return json.loads(data), spec


def promote(client, key, spec, *, audit_only=False):
    """Copy one verified object to its immutable public address, or check the copy there."""
    source = params(BUCKET, SOURCE + key)
    dest = params(PUBLIC, PREFIX + key)
    staged = head(client, source)
    verify(key, staged, spec)
    prior = head(client, dest)
    if prior is not None or audit_only:
        verify(key, prior, spec)
        return
    options = {
        "CopySource": {"Bucket": BUCKET, "Key": source["Key"]},
        "CopySourceIfMatch": staged["ETag"],
        "ExpectedSourceBucketOwner": ACCOUNT,
    }
    settings = {
        "Metadata": {"sha256": spec["sha256"]},
        "ContentType": staged.get("ContentType", "application/octet-stream"),
        "CacheControl": "public,max-age=31536000,immutable",
    }
    checksum = spec["s3_checksum_sha256"]
    if "-" not in checksum:
        client.copy_object(
            **dest,
            **options,
            **settings,
            MetadataDirective="REPLACE",
            IfNoneMatch="*",
            ChecksumAlgorithm="SHA256",
        )
    else:
        copy_parts(client, key, spec, dest, options, settings)
    verify(key, head(client, dest), spec)


def copy_parts(client, key, spec, dest, options, settings):
    """Copy a large object in the parts of its staged upload."""
    checksum = spec["s3_checksum_sha256"]
    count = int(checksum.rsplit("-", 1)[1])
    if count != (spec["bytes"] + PART_BYTES - 1) // PART_BYTES:
        raise ValueError("Multipart size differs from the writer: " + key)
    job = client.create_multipart_upload(
        **dest, **settings, ChecksumType="COMPOSITE", ChecksumAlgorithm="SHA256"
    )["UploadId"]

    def copy_part(i):
        start = (i - 1) * PART_BYTES
        stop = min(i * PART_BYTES, spec["bytes"]) - 1
        observed = client.upload_part_copy(
            **dest,
            **options,
            UploadId=job,
            PartNumber=i,
            CopySourceRange=f"bytes={start}-{stop}",
        )["CopyPartResult"]
        return {
            "PartNumber": i,
            "ETag": observed["ETag"],
            "ChecksumSHA256": observed["ChecksumSHA256"],
        }

    try:
        with ThreadPoolExecutor(max_workers=6) as pool:
            parts = list(pool.map(copy_part, range(1, count + 1)))
        whole = sha256(b"".join(base64.b64decode(p["ChecksumSHA256"]) for p in parts))
        composite = base64.b64encode(whole.digest()).decode()
        if checksum != f"{composite}-{count}":
            raise ValueError("Copied parts differ from the staged checksum: " + key)
        client.complete_multipart_upload(
            **dest, UploadId=job, IfNoneMatch="*", MultipartUpload={"Parts": parts}
        )
    except BaseException:
        client.abort_multipart_upload(**dest, UploadId=job)
        raise
