"""Extract selected observer records from a stored LSS 202 run."""

from contextlib import closing, contextmanager
import io
import json
from math import prod
import os
import struct
from urllib.parse import unquote, urlsplit
import zipfile

import numpy as np


SCHEMA = "oph.mamenas-visser.lss202.records.v1"
LOCAL_HEADER = struct.Struct("<4s22xHH")
OWNER_SIZE = 52
IDENTITY_FIELDS = (
    "schema",
    "level",
    "center",
    "radius",
    "halo_radius",
    "arm",
    "sweeps",
    "draw_scheme",
    "topology_digest",
    "records_sha256",
)


class S3Object(io.RawIOBase):
    """A seekable immutable view of one private S3 object."""

    def __init__(self, client, bucket, key):
        super().__init__()
        self.client = client
        self.location = {"Bucket": bucket, "Key": key}
        info = client.head_object(**self.location)
        self.size = info["ContentLength"]
        self.etag = info["ETag"]
        self.position = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=os.SEEK_SET):
        position = {os.SEEK_SET: 0, os.SEEK_CUR: self.position, os.SEEK_END: self.size}[
            whence
        ] + offset
        if position < 0:
            raise OSError("Seek before the start of the S3 object")
        self.position = position
        return position

    def readinto(self, buffer):
        count = min(len(buffer), self.size - self.position)
        if count <= 0:
            return 0
        first = self.position
        last = first + count - 1
        response = self.client.get_object(
            **self.location, Range=f"bytes={first}-{last}", IfMatch=self.etag
        )
        with closing(response["Body"]) as body:
            if response.get("ContentRange") != f"bytes {first}-{last}/{self.size}":
                raise OSError("Unexpected S3 response range")
            data = body.read(count)
        if len(data) != count:
            raise OSError("Incomplete S3 response range")
        buffer[:count] = data
        self.position += count
        return count


@contextmanager
def open_source(location):
    if not location.startswith("s3://"):
        with open(location, "rb") as stream:
            yield stream
        return

    uri = urlsplit(location)
    if not uri.netloc or len(uri.path) < 2 or uri.query or uri.fragment:
        raise ValueError("Supply an S3 URI of the form s3://bucket/key")
    try:
        import boto3
        from botocore.exceptions import BotoCoreError, ClientError
    except ImportError as exc:
        raise ValueError("Install boto3 for s3:// queries") from exc
    try:
        with io.BufferedReader(
            S3Object(boto3.client("s3"), uri.netloc, unquote(uri.path[1:]))
        ) as stream:
            yield stream
    except (BotoCoreError, ClientError) as exc:
        raise OSError(f"S3 archive could not be read. {exc}") from exc


def read_bytes(stream, offset, size):
    stream.seek(offset)
    data = stream.read(size)
    if len(data) != size:
        raise ValueError("Incomplete record archive")
    return data


def array_offset(stream, entry, expected_shape, expected_dtype):
    if entry.compress_type != zipfile.ZIP_STORED or entry.flag_bits & 1:
        raise ValueError(
            f"Direct queries require a stored ZIP member for {entry.filename}"
        )
    signature, name_size, extra_size = LOCAL_HEADER.unpack(
        read_bytes(stream, entry.header_offset, LOCAL_HEADER.size)
    )
    if signature != b"PK\x03\x04":
        raise ValueError(f"Invalid local ZIP header for {entry.filename}")
    member = entry.header_offset + LOCAL_HEADER.size + name_size + extra_size
    stream.seek(member)
    version = np.lib.format.read_magic(stream)
    readers = {
        (1, 0): np.lib.format.read_array_header_1_0,
        (2, 0): np.lib.format.read_array_header_2_0,
    }
    if version not in readers:
        raise ValueError(f"Unsupported NPY header version {version}")
    shape, fortran, dtype = readers[version](stream)
    offset = stream.tell()
    if (
        shape != expected_shape
        or fortran
        or dtype.str != expected_dtype
        or offset + prod(shape) * dtype.itemsize != member + entry.file_size
    ):
        raise ValueError(f"Unexpected layout for {entry.filename}")
    return offset


class RecordArchive:
    def __init__(self, stream):
        self.stream = stream
        with zipfile.ZipFile(stream) as archive:
            with archive.open("metadata.npy") as member:
                metadata = np.load(member, allow_pickle=False)
            self.metadata = json.loads(metadata.item())
            if (
                self.metadata.get("schema") != SCHEMA
                or self.metadata.get("level") != 202
            ):
                raise ValueError("Expected a level-202 formation record archive")
            self.owner_count = self.metadata["core_owners"]
            self.sweeps = self.metadata["sweeps"]
            if (
                type(self.owner_count) is not int
                or type(self.sweeps) is not int
                or self.owner_count < 1
                or self.sweeps < 1
            ):
                raise ValueError("Invalid owner or sweep count in run metadata")
            self.layouts = {
                "owner_bytes": ((self.owner_count, OWNER_SIZE), "|u1"),
                "words": ((self.owner_count,), "<u2"),
                "sign_banks": ((self.sweeps, self.owner_count, 33), "|u1"),
                "click_words": ((self.sweeps, self.owner_count, 2), "<u2"),
            }
            self.offsets = {
                name: array_offset(stream, archive.getinfo(f"{name}.npy"), shape, dtype)
                for name, (shape, dtype) in self.layouts.items()
            }

    def map_array(self, name):
        """Map one observer array from a real file without extracting its bytes."""
        shape, dtype = self.layouts[name]
        return np.memmap(
            self.stream, dtype=dtype, mode="r", offset=self.offsets[name], shape=shape
        )

    def owner_row(self, owner):
        if not 0 <= owner < 20 * 4**202:
            raise ValueError(f"Address {owner} is outside the level-202 sphere")
        target = owner.to_bytes(OWNER_SIZE, "big")
        left, right = 0, self.owner_count
        while left < right:
            row = (left + right) // 2
            address = read_bytes(
                self.stream, self.offsets["owner_bytes"] + OWNER_SIZE * row, OWNER_SIZE
            )
            if target == address:
                return row
            if target < address:
                right = row
            else:
                left = row + 1
        raise ValueError(f"Owner {owner} is outside the reported core")

    def owner_record(self, owner, sweeps):
        row = self.owner_row(owner)
        word = read_bytes(self.stream, self.offsets["words"] + 2 * row, 2)
        history = []
        for sweep in sweeps:
            offset = (sweep - 1) * self.owner_count + row
            banks = read_bytes(
                self.stream, self.offsets["sign_banks"] + 33 * offset, 33
            )
            clicks = read_bytes(
                self.stream, self.offsets["click_words"] + 4 * offset, 4
            )
            a, b = struct.unpack("<HH", clicks)
            history.append(
                {
                    "sweep": sweep,
                    "sign_banks": list(banks),
                    "click_word_A": a,
                    "click_word_B": b,
                    "coincident_ports": [
                        port for port in range(12) if (a & b) >> port & 1
                    ],
                }
            )
        return {
            "owner": str(owner),
            "sector_word": int.from_bytes(word, "little"),
            "history": history,
        }

    def query(self, owners, sweeps):
        if not owners:
            if sweeps:
                raise ValueError("Supply --owner when selecting sweeps")
            return self.metadata
        if any(not 1 <= sweep <= self.sweeps for sweep in sweeps):
            raise ValueError(f"Select sweeps from 1 through {self.sweeps}")
        sweeps = sweeps or range(1, self.sweeps + 1)
        return {
            "run": {field: self.metadata[field] for field in IDENTITY_FIELDS},
            "owners": [self.owner_record(owner, sweeps) for owner in owners],
        }
