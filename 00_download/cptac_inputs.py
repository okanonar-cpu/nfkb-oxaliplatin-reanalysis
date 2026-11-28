"""Retrieve/verify required CPTAC inputs, without bundling manual data.

Default: verify staged inputs only.
--download-public: fetch LinkedOmics files from exact URLs.
--accept-pdc-dua: the person running this command confirms they have read and
accepted the PDC data-use terms; only then submit acceptDUA:true queries.
Every payload must match the frozen uncompressed byte count and SHA-256.
"""
from pathlib import Path
import argparse
import csv
import gzip
import hashlib
import json
import shutil
import tempfile
import requests

ROOT=Path(__file__).resolve().parents[1]
MANIFEST=Path(__file__).with_name('cptac_raw_manifest.csv')


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda:handle.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


def check(path,row):
    return (path.is_file() and path.stat().st_size==int(row['bytes'])
            and digest(path)==row['sha256'])


def retrieve(row,directory,accept_pdc=False):
    """Stage a completed download locally; caller verifies it before use."""
    directory=Path(directory)
    directory.mkdir(parents=True,exist_ok=True)
    payload=directory/row['file']
    if row['source_type']=='LinkedOmics':
        with tempfile.NamedTemporaryFile(dir=directory,delete=False) as temporary:
            downloaded=Path(temporary.name)
            with requests.get(row['url'],stream=True,timeout=(20,180)) as response:
                response.raise_for_status()
                for block in response.iter_content(1024*1024):
                    if block:temporary.write(block)
        try:
            if row['url'].endswith('.gz'):
                with gzip.open(downloaded,'rb') as source,payload.open('wb') as dest:
                    shutil.copyfileobj(source,dest,1024*1024)
            else:
                downloaded.replace(payload)
        finally:
            downloaded.unlink(missing_ok=True)
    elif row['source_type']=='PDC':
        if not accept_pdc:
            raise PermissionError('PDC data-use agreement acceptance required; see CPTAC_RETRIEVAL.md')
        response=requests.post(row['url'],json={'query':row['query']},timeout=(20,600))
        response.raise_for_status()
        record=response.json()
        if record.get('errors'):
            raise RuntimeError(str(record['errors']))
        value=record['data'][row['pdc_field']]
        if row['serialization']=='json.dump(value[0], indent=1)':
            value=value[0]
            text=json.dumps(value,indent=1)
        else:
            text=json.dumps(value)
        payload.write_text(text)
    else:
        raise ValueError('Unknown source type '+row['source_type'])
    return payload


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--download-public',action='store_true')
    parser.add_argument('--accept-pdc-dua',action='store_true')
    parser.add_argument('--outdir',type=Path,default=ROOT/'work/cptac')
    args=parser.parse_args()
    with MANIFEST.open(newline='') as handle:
        rows=[r for r in csv.DictReader(handle) if r['required']=='yes']
    receipts=[]
    staging=ROOT/'work/cptac_download_staging'
    for row in rows:
        target=args.outdir/row['file']
        receipt=dict(file=row['file'],status='MISSING_OR_MISMATCH',
                     expected_bytes=int(row['bytes']),expected_sha256=row['sha256'])
        if check(target,row):
            receipt['status']='STAGED_BYTES_VERIFIED'
        elif ((row['source_type']=='LinkedOmics' and args.download_public)
              or (row['source_type']=='PDC' and args.accept_pdc_dua)):
            downloaded=retrieve(row,staging,accept_pdc=args.accept_pdc_dua)
            receipt['received_bytes']=downloaded.stat().st_size
            receipt['received_sha256']=digest(downloaded)
            if check(downloaded,row):
                args.outdir.mkdir(parents=True,exist_ok=True)
                downloaded.replace(target)
                receipt['status']='RETRIEVED_BYTES_VERIFIED'
            else:
                receipt['status']='PUBLISHER_BYTES_DIFFER_STOP'
        receipts.append(receipt)
        print(json.dumps(receipt),flush=True)
    (ROOT/'work').mkdir(exist_ok=True)
    (ROOT/'work/cptac_input_receipt.json').write_text(json.dumps(receipts,indent=2)+'\n')
    if any(r['status'] not in ['STAGED_BYTES_VERIFIED','RETRIEVED_BYTES_VERIFIED'] for r in receipts):
        raise SystemExit('Required CPTAC input missing/mismatched; no statistical stages started.')


if __name__=='__main__':
    main()
