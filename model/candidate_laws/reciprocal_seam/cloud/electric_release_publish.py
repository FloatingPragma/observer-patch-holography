"""Verify the complete electric release and expose the primary register after all members are durable."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import PurePosixPath

import boto3
from botocore.config import Config
from cryptography.hazmat.primitives import serialization

from .. import RELEASE
from .electric_audits import ANCHOR, ANCHOR_SHA, download
from .electric_publish import DEST_ROOT, PUBLIC, SOURCE_ROOT, TEN, authenticated_json, params, promote, registered_members, verify
from .electric_sources import ARCHIVE, SCHEMA, SCHEMA_MEMBER
from .electric_storage import BUCKET, REGION, head


def release_inventory(client):
    members = {}
    markers = {}
    registrations = {}
    for marker in ('catalogue.json','supplementary.json'):
        runs, data, manifests, token = registered_members(client,marker)
        if runs.keys() & registrations.keys() or members.keys() & (data.keys() | manifests.keys()):
            raise ValueError('Overlapping run registrations')
        registrations.update({name:card['manifest_sha256'] for name,card in runs.items()})
        members.update(data)
        members.update(manifests)
        markers[marker] = token

    sources, markers['sources.json'] = authenticated_json(client,'sources.json')
    audits, markers['audits.json'] = authenticated_json(client,'audits.json')
    key_data = ANCHOR.read_bytes()
    signature = download(client,SOURCE_ROOT+'audits.ed25519')
    if (sha256(key_data).hexdigest() != ANCHOR_SHA or audits['verified_manifests_sha256'] != registrations
            or audits['release'] != RELEASE or sources['release'] != RELEASE
            or len(registrations) != len(TEN)+1 or set(audits['complete_level202_graphs']) != set(audits['complete_level202_discoveries'])
            or set(audits['three_site_electrode_observations']) != set(audits['complete_level202_graphs'])
            or set(sources['sources']) != {ARCHIVE,'source/replay.md',SCHEMA}
            or audits['scientific_source_register'] != {'manifest':'sources.json','sha256':markers['sources.json']['sha256'],'native_layout':SCHEMA}
            or sources['sources'][SCHEMA]['sha256'] != sources['scientific_files_sha256'][SCHEMA_MEMBER]):
        raise ValueError('Signed audits, scientific sources and native registries identify different acquisitions')
    serialization.load_pem_public_key(key_data).verify(signature,download(client,SOURCE_ROOT+'audits.json'))
    sig_head = head(client,params(BUCKET,SOURCE_ROOT+'audits.ed25519'))
    members['audits.ed25519'] = {'bytes':len(signature),'sha256':sha256(signature).hexdigest(),
                                  's3_checksum_sha256':sig_head['ChecksumSHA256']}
    for root, inputs in (('audits',audits['files']),('source',sources['sources'])):
        for path, spec in inputs.items():
            if (not path.startswith(root+'/') or '..' in PurePosixPath(path).parts or path in members or path in markers):
                raise ValueError('Unexpected or duplicate ancillary asset: '+path)
            members[path] = spec
    return members, markers, registrations


def run(publish=False, audit_public=False):
    client = boto3.client('s3',region_name=REGION,config=Config(max_pool_connections=72,retries={'mode':'standard','max_attempts':8}))
    members, markers, registrations = release_inventory(client)
    ordered = ('sources.json','audits.json','supplementary.json','catalogue.json')
    if set(markers) != set(ordered):
        raise ValueError('Incomplete release entry points')
    def check_private(item):
        name, expected = item
        verify(name,head(client,params(BUCKET,SOURCE_ROOT+name)),expected)
    def check_public(item):
        name, expected = item
        verify(name,head(client,params(PUBLIC,DEST_ROOT+name)),expected)
    with ThreadPoolExecutor(max_workers=12) as pool:
        all_objects = members | markers
        list(pool.map(check_private,all_objects.items()))
        print(f'Verified {len(all_objects)} private archive objects for {len(registrations)} registered runs.',flush=True)
        if publish:
            def copy(item):
                promote(client,*item)
            list(pool.map(copy,members.items()))
            list(pool.map(check_public,members.items()))
            for name in ordered:
                promote(client,name,markers[name])
                print('Verified public '+name+' '+markers[name]['sha256'],flush=True)
        if publish or audit_public:
            list(pool.map(check_public,all_objects.items()))
    result = {'release':RELEASE,'run_manifests_sha256':registrations,'objects':len(all_objects),
              'bytes':sum(spec['bytes'] for spec in all_objects.values()),
              'registry_sha256':{name:spec['sha256'] for name,spec in markers.items()},
              'verified_private':True,'verified_public':publish or audit_public}
    print(json.dumps(result),flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    op = parser.add_mutually_exclusive_group()
    op.add_argument('--publish',action='store_true')
    op.add_argument('--audit-public',action='store_true')
    args = parser.parse_args()
    run(args.publish,args.audit_public)
