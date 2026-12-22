"""Read Sloan's repository-provided checksums and version URLs for the original fits."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5
import json
from pathlib import Path
import subprocess
from urllib.parse import urljoin
from xml.etree import ElementTree

from acquire_surveys import HERE, SETS, members

PROPERTY = b'<D:propfind xmlns:D="DAV:" xmlns:S="http://subversion.tigris.org/xmlns/dav/"><D:prop><D:checked-in/><D:getetag/><D:getcontentlength/><S:md5-checksum/></D:prop></D:propfind>'
NS = {"d": "DAV:", "s": "http://subversion.tigris.org/xmlns/dav/"}


def properties(item):
    name, url = item
    block = subprocess.check_output(
        [
            "curl",
            "-fsSL",
            "--retry",
            "3",
            "--max-time",
            "45",
            "-X",
            "PROPFIND",
            "-H",
            "Depth: 0",
            "-H",
            "Content-Type: text/xml",
            "--data-binary",
            "@-",
            url,
        ],
        input=PROPERTY,
    )
    doc = ElementTree.fromstring(block)

    def prop(key):
        value = doc.findtext(".//d:prop/" + key, namespaces=NS)
        if not value:
            raise ValueError(f"{name} lacks {key}")
        return value

    return name, {
        "source": url,
        "version_resource": urljoin(url, prop("d:checked-in/d:href")),
        "etag": prop("d:getetag"),
        "bytes": int(prop("d:getcontentlength")),
        "release_md5": prop("s:md5-checksum"),
    }


def verify_cached(cache, catalog):
    for file, value in catalog.items():
        raw = (cache / file).read_bytes()
        if (
            len(raw) != value["bytes"]
            or md5(raw, usedforsecurity=False).hexdigest() != value["release_md5"]
        ):
            raise ValueError("Original Sloan repository digest mismatch at " + file)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--cache", type=Path)
    args = ap.parse_args()
    use = members()
    names = [f"base_{kind}_{i}.txt" for kind in SETS for i in range(1, 5)]
    with ThreadPoolExecutor(6) as pool:
        catalog = dict(pool.map(properties, ((k, use[k]) for k in names)))
    path = HERE / "sloan-repository.json"
    if args.write and not path.exists():
        path.write_text(json.dumps(catalog, indent=2) + "\n")
    if json.loads(path.read_bytes()) != catalog:
        raise ValueError("Changed official Sloan version metadata")
    if args.cache:
        verify_cached(args.cache, catalog)
    print(
        "Verified version resource, byte length and repository-provided checksum for all sixteen survey chains."
    )
