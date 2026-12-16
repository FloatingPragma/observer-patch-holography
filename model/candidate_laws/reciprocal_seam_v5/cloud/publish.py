"""Preflight by default. Release only allowlisted measurements, then manifests last."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256

from .archive import INPUTS, JOB, LAW, ORDER, PREFIX, RECEIPTS, RELEASE, check
from .records import compare, compare_exchanges


def snapshot(key, doc, stamp):
    raw = (json.dumps(doc, indent=2, allow_nan=False) + "\n").encode()
    assert len(raw) == stamp["bytes"] and sha256(raw).hexdigest() == stamp["sha256"], (
        key
    )
    dest = RECEIPTS / key
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        assert dest.read_bytes() == raw, key
    else:
        dest.write_bytes(raw)


def run(action, names):
    import boto3
    from botocore.config import Config

    from ...reciprocal_seam.cloud import electric_publish as public
    from ...reciprocal_seam.cloud import electric_storage as storage

    assert __debug__ and action in {"publish", "check", "audit"}
    cfg = Config(
        max_pool_connections=56,
        retries={"max_attempts": 7},
        connect_timeout=6,
        read_timeout=150,
        s3={"us_east_1_regional_endpoint": "regional"},
    )
    assert (
        boto3.client("sts", region_name=storage.REGION).get_caller_identity()["Account"]
        == storage.ACCOUNT
    )
    client = boto3.client("s3", region_name=storage.REGION, config=cfg)
    public.SOURCE_ROOT = f"runs/{JOB}/results/"
    public.DEST_ROOT = PREFIX

    def transfer(task):
        key, stamp = task
        if action == "check":
            where = public.params(storage.BUCKET, public.SOURCE_ROOT + key)
            public.verify(key, storage.head(client, where), stamp)
        else:
            public.promote(client, key, stamp, audit_only=(action == "audit"))

    def fetch(key, pin=None):
        data, stamp = public.authenticated_json(client, key, pin)
        snapshot(key, data, stamp)
        return data, stamp

    plan, src = fetch("inputs.json", INPUTS)
    assert (plan["law"], plan["release"]) == (LAW, RELEASE)
    assert set(plan["preparation"]) == set(ORDER)
    if names:
        assert action == "check" and set(names) <= set(ORDER)
        root = None
    else:
        campaign, root = fetch("campaign.json")
        assert (
            campaign["schema"],
            campaign["job"],
            campaign["law"],
            campaign["release"],
        ) == ("oph.seam-v5.campaign.v1", JOB, LAW, RELEASE)
        assert set(campaign["runs"]) == set(ORDER) and campaign["inputs"] == src
        names = ORDER
    data = {}
    markers = []
    for name in names:
        path = name + "/manifest.json"
        meta, stamp = public.authenticated_json(client, path)
        files = check(name, meta, plan)
        total = sum(f["bytes"] for f in files.values())
        if root:
            assert campaign["runs"][name] == dict(
                manifest=path, **stamp, data_bytes=total, files=len(files)
            )
        summaries = []
        contracted = ["material/summary.json", "material/electric-summary.json"]
        if name == ORDER[-1]:
            contracted.extend(
                [
                    "journals/histories.json",
                    "journals/exchanges.json",
                    "catalogue/central.json",
                ]
            )
        for file in contracted:
            object_key = f"{name}/{file}"
            summary, verified = public.authenticated_json(
                client, object_key, files[object_key]["sha256"]
            )
            assert verified["bytes"] == files[object_key]["bytes"]
            raw = client.get_object(
                **public.params(storage.BUCKET, public.SOURCE_ROOT + object_key)
            )["Body"].read()
            assert sha256(raw).hexdigest() == verified["sha256"]
            dest = RECEIPTS / object_key
            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists():
                assert dest.read_bytes() == raw
            else:
                dest.write_bytes(raw)
            summaries.append(summary)
        compare(meta, *summaries[:2])
        if name == ORDER[-1]:
            compare_exchanges(meta, *summaries[2:4])
            assert len(summaries[4]) == 21
        snapshot(path, meta, stamp)
        markers.append((path, stamp))
        data.update(files)
        print(name, len(files), total, stamp["sha256"], flush=True)
    if action != "check":
        with ThreadPoolExecutor(16) as pool:

            def preflight(task):
                key, stamp = task
                public.verify(
                    key,
                    storage.head(
                        client, public.params(storage.BUCKET, public.SOURCE_ROOT + key)
                    ),
                    stamp,
                )

            list(pool.map(preflight, data.items()))
    items = sorted(data.items(), key=lambda x: -x[1]["bytes"])
    with ThreadPoolExecutor(6 if action == "publish" else 16) as pool:
        for i, _ in enumerate(pool.map(transfer, items), 1):
            if i % 25 == 0:
                print(action, i, len(items), flush=True)
    transfer(("inputs.json", src))
    for marker in markers:
        transfer(marker)
    if root:
        transfer(("campaign.json", root))
    print(
        action,
        "complete",
        len(data),
        sum(v["bytes"] for v in data.values()),
        root["sha256"] if root else "partial preflight",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "action", choices=["check", "publish", "audit"], default="check", nargs="?"
    )
    ap.add_argument(
        "--run", action="append", choices=ORDER, help="Staging preflight only."
    )
    args = ap.parse_args()
    run(args.action, args.run)
