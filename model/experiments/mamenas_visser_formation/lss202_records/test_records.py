"""Check address and sweep offsets against stored NumPy members."""

import io
import json

import numpy as np
import pytest

from . import OWNER_SIZE, RecordArchive, S3Object, SCHEMA


FIRST_OWNER = 10**120
OWNERS = 5_000
SWEEPS = 32


@pytest.fixture
def archive_file(tmp_path):
    source = tmp_path / "records.npz"
    owner_bytes = b"".join(
        (FIRST_OWNER + 2 * row).to_bytes(OWNER_SIZE, "big") for row in range(OWNERS)
    )
    owners = np.frombuffer(owner_bytes, dtype="u1").reshape(-1, OWNER_SIZE)
    words = np.arange(OWNERS, dtype="<u2") & 4095
    banks = np.arange(SWEEPS * OWNERS * 33, dtype="u1").reshape(SWEEPS, OWNERS, 33)
    clicks = (np.arange(SWEEPS * OWNERS * 2, dtype="<u2") & 4095).reshape(
        SWEEPS, OWNERS, 2
    )
    metadata = {
        "schema": SCHEMA,
        "level": 202,
        "center": str(FIRST_OWNER),
        "radius": 64,
        "halo_radius": 96,
        "arm": "native",
        "sweeps": SWEEPS,
        "core_owners": OWNERS,
        "draw_scheme": "oph/mamenas-visser/aligned-eight-shot/v1",
        "topology_digest": "0" * 64,
        "records_sha256": {},
    }
    np.savez(
        source,
        metadata=json.dumps(metadata),
        owner_bytes=owners,
        words=words,
        sign_banks=banks,
        click_words=clicks,
    )
    return source, metadata


def test_query_and_mapping_match_npz(archive_file):
    path, metadata = archive_file
    row = OWNERS - 1
    owner = FIRST_OWNER + 2 * row
    with path.open("rb") as src, np.load(path, allow_pickle=False) as expected:
        reader = RecordArchive(src)
        assert reader.query([], []) == metadata
        records = reader.query([owner], [1, SWEEPS])["owners"][0]
        assert records["owner"] == str(owner)
        assert records["sector_word"] == expected["words"][row]
        banks = expected["sign_banks"]
        clicks = expected["click_words"]
        np.testing.assert_array_equal(
            reader.map_array("sign_banks")[:, row], banks[:, row]
        )
        for sweep, record in zip((0, SWEEPS - 1), records["history"], strict=True):
            assert record["sign_banks"] == banks[sweep, row].tolist()
            a, b = map(int, clicks[sweep, row])
            assert (record["click_word_A"], record["click_word_B"]) == (a, b)
            assert record["coincident_ports"] == [
                p for p in range(12) if (a & b) >> p & 1
            ]
        with pytest.raises(ValueError, match="outside the reported core"):
            reader.query([owner - 1], [1])
        with pytest.raises(ValueError, match="Select sweeps"):
            reader.query([owner], [0])


def test_object_queries_use_only_pinned_ranges(archive_file):
    path, _ = archive_file
    size = path.stat().st_size

    class FakeS3:
        transferred = 0

        def head_object(self, **kwargs):
            assert kwargs == {"Bucket": "run", "Key": "records.npz"}
            return {"ContentLength": size, "ETag": '"archived"'}

        def get_object(self, *, Range, IfMatch, **kwargs):
            assert kwargs == {"Bucket": "run", "Key": "records.npz"}
            assert IfMatch == '"archived"'
            first, last = map(int, Range.removeprefix("bytes=").split("-"))
            assert 0 <= first <= last < size
            src.seek(first)
            data = src.read(last - first + 1)
            self.transferred += len(data)
            return {
                "ContentRange": f"bytes {first}-{last}/{size}",
                "Body": io.BytesIO(data),
            }

    with path.open("rb") as src, path.open("rb") as local:
        client = FakeS3()
        with io.BufferedReader(S3Object(client, "run", "records.npz")) as remote:
            args = [FIRST_OWNER + 4_096], [1, SWEEPS]
            assert RecordArchive(remote).query(*args) == RecordArchive(local).query(
                *args
            )
    assert 0 < client.transferred < size // 10
