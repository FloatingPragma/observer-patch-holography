"""Publish the actual scientific code and static calibration, indexed separately from the measurements."""
import argparse
import gzip
from hashlib import file_digest, sha256
from io import BytesIO
import json
from pathlib import Path
import tarfile

import boto3

from .. import RELEASE
from .electric_publish import DEST_ROOT, PUBLIC, SOURCE_ROOT, authenticated_json, params, promote, verify
from .electric_receipt_notes import OLD, NEW, update
from .electric_storage import BUCKET, REGION, head, upload, write_json

LAW = Path(__file__).resolve().parents[1]
ARCHIVE = 'source/native-scientific-source.tar.gz'
SCHEMA = 'source/native-row-schema.json'
SCHEMA_MEMBER = 'rer/model/candidate_laws/reciprocal_seam/coupled/row_schema.json'
INPUTS = {
    "science-1.tar.gz":"0bf835b4da614d18fee0afa4b4d38f1b255b45d5b815c90350a168feada4bf62",
    "science-2.tar.gz":"2947e07be2a3da851cde71641661b16ef8070242c2405b43b6e4068119b9052b",
    "supplement-1.tar.gz":"70a275d858226675a728ec84db94e70840caa9c5f08b3af8bff6e077459c19a2",
    "bundle.tar.gz":"1a1dff8e14912ac309ad110c8812b526c3322924157a37ba76b1e8053f2e302a",
}


def build(scratch):
    static = {"pilot-geometry.json","row_schema.json","tables.bin.gz","inputs.json","manifest.json"}
    entries = {}
    for name, expected in INPUTS.items():
        path = scratch/name
        with path.open("rb") as stream:
            if file_digest(stream,"sha256").hexdigest() != expected:
                raise ValueError("Unregistered AWS source: "+name)
        with tarfile.open(path,"r:gz") as archive:
            for member in archive:
                key = member.name
                if not member.isfile():
                    continue
                if name == "bundle.tar.gz":
                    if not key.startswith(("deps/boundary/","deps/cloud/geometry/")):
                        continue
                elif (key.endswith((".py",".cpp",".hpp")) or "/carriers/" in key and key.endswith(".npz")
                      or "/reference/" in key and key.endswith(".txt") or Path(key).name in static):
                    if key.endswith("/runs/manifest.json"):
                        continue
                else:
                    continue
                content = archive.extractfile(member).read()
                if key.endswith("/complete_journal.py"):
                    content = content.replace(OLD.encode(),NEW.encode())
                entries[key] = content
    for source in ("electric_bundle.py","large_slice_bootstrap.sh","electric_bootstrap.sh","electric_receipt_notes.py",
                   "electric_publish.py","electric_sources.py"):
        entries["rer/model/candidate_laws/reciprocal_seam/cloud/"+source] = (LAW/"cloud"/source).read_bytes()
    entries["README.md"] = (LAW/"cloud/electric_replay.md").read_bytes()
    archive = scratch/"native-scientific-source.tar.gz"
    with archive.open("wb") as file,gzip.GzipFile(fileobj=file,mode="wb",mtime=0,filename="") as gz,tarfile.open(fileobj=gz,mode="w|") as bundle:
        for name,content in sorted(entries.items()):
            meta = tarfile.TarInfo(name)
            meta.mtime = 0
            meta.mode = 0o644
            meta.size = len(content)
            bundle.addfile(meta,BytesIO(content))
    return archive,{name:sha256(data).hexdigest() for name,data in sorted(entries.items())}


def register_schema(client, scratch, index):
    spec = index['sources'][ARCHIVE]
    remote = client.get_object(**params(BUCKET,SOURCE_ROOT+ARCHIVE),ChecksumMode='ENABLED')
    verify(ARCHIVE,remote,spec)
    with remote['Body'] as stream:
        raw = stream.read()
    if sha256(raw).hexdigest() != spec['sha256']:
        raise ValueError('Source archive bytes disagree with their registration')
    with tarfile.open(fileobj=BytesIO(raw),mode='r:gz') as archive:
        member = archive.getmember(SCHEMA_MEMBER)
        if not member.isfile() or member.size > 65536:
            raise ValueError('Unexpected native material schema member')
        data = archive.extractfile(member).read()
    if sha256(data).hexdigest() != index['scientific_files_sha256'][SCHEMA_MEMBER]:
        raise ValueError('Direct material schema differs from the enrolled source')
    schema_file = scratch/'acquired-row-schema.json'
    schema_file.write_bytes(data)
    return upload(client,BUCKET,SOURCE_ROOT+SCHEMA,schema_file)


def prepare(scratch, publish):
    client = boto3.client('s3',region_name=REGION)
    prior = head(client,params(BUCKET,SOURCE_ROOT+'sources.json'))
    if prior:
        index, initial = authenticated_json(client,'sources.json')
        if index['release'] != RELEASE:
            raise ValueError('Different scientific source registration')
    else:
        archive, entries = build(scratch)
        source = upload(client,BUCKET,SOURCE_ROOT+ARCHIVE,archive)
        instructions = upload(client,BUCKET,SOURCE_ROOT+'source/replay.md',LAW/'cloud/electric_replay.md')
        index = {"schema":"oph.reciprocal-seam.observations.sources.v1","release":RELEASE,
             "sources":{ARCHIVE:source,"source/replay.md":instructions},
             "aws_source_bundles_sha256":{"primary":INPUTS["science-1.tar.gz"],"completion":INPUTS["science-2.tar.gz"],
                                          "supplement":INPUTS["supplement-1.tar.gz"],"geometry_lineage":INPUTS["bundle.tar.gz"]},
             "scientific_files_sha256":entries,
             "geometry_inputs":"Native geometry arrays for the actual preparations are in each run manifest. The complete geometry compiler and its angular certificate inputs are in this source archive."}
    schema = register_schema(client,scratch,index)
    old_schema = index['sources'].get(SCHEMA)
    if old_schema and old_schema != schema:
        raise ValueError('Previously registered direct schema changed')
    if prior and old_schema is None and head(client,params(PUBLIC,DEST_ROOT+'sources.json')) is not None:
        raise ValueError('A published scientific source registration is immutable')
    index['sources'][SCHEMA] = schema
    output = scratch/'sources.json'
    write_json(output,index)
    token = update(client,'sources.json',initial,index) if prior else upload(client,BUCKET,SOURCE_ROOT+'sources.json',output)
    if publish:
        for key,spec in (index['sources'] | {'sources.json':token}).items():
            promote(client,key,spec)
    print(json.dumps({'sha256':token['sha256'],'source_sha256':index['sources'][ARCHIVE]['sha256'],
                      'source_bytes':index['sources'][ARCHIVE]['bytes'],'material_schema_sha256':schema['sha256']},indent=2))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("scratch",type=Path)
    cli.add_argument("--publish",action="store_true")
    args = cli.parse_args()
    prepare(args.scratch,args.publish)
