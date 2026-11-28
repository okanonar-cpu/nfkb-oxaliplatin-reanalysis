"""Optional check: re-download public inputs and compare them with the pinned checksums.

Inputs are streamed and compared to the pinned SHA-256; no analysis input is written.
The --include-large flag upgrades the CTRP HEAD pilot to full byte verification.
All failures remain explicit. No authenticated/manual source is downloaded.
"""
from pathlib import Path
import hashlib
import json
import time
import argparse
from datetime import date
from html.parser import HTMLParser
import requests
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def fetch_antibody_definition():
    """Save the external category definition, not an antibody-specific r."""
    url='https://bioinformatics.mdanderson.org/public-software/mclp/'
    response=requests.get(url,timeout=(15,45))
    response.raise_for_status()
    class Text(HTMLParser):
        def __init__(self):
            super().__init__()
            self.parts=[]
        def handle_data(self,data):
            self.parts.extend(data.split())
    parser=Text()
    parser.feed(response.text)
    text=' '.join(parser.parts)
    start=text.index('How do we define the antibody validation status?')
    record=dict(url=url,retrieved_date=date.today().isoformat(),
                excerpt=text[start:start+650],
                interpretation='Category thresholds; not a measured antibody-specific Pearson correlation.')
    source=ROOT/'data/sources'
    source.mkdir(parents=True,exist_ok=True)
    (source/'MCLP_antibody_validation.html').write_bytes(response.content)
    (source/'MCLP_antibody_validation_source.json').write_text(json.dumps(record,indent=2)+'\n')
    return record


def verify_stream(row):
    start=time.monotonic()
    h=hashlib.sha256()
    size=0
    with requests.get(row.url,stream=True,timeout=(15,90)) as response:
        response.raise_for_status()
        final_url=response.url
        for block in response.iter_content(1024*1024):
            if block:
                h.update(block)
                size+=len(block)
    actual=h.hexdigest()
    return dict(status='BYTE_IDENTITY_VERIFIED' if actual==row.sha256 else 'BYTE_IDENTITY_MISMATCH',
                final_url=final_url,received_bytes=size,sha256=actual,
                elapsed_seconds=time.monotonic()-start)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--include-large',action='store_true')
    args=parser.parse_args()
    manifest=pd.read_csv(ROOT/'00_download/inputs_manifest.csv')
    records=[]
    for row in manifest[manifest.dataset.isin(['gdsc2_fitted','ccle_rppa','ctrpv2_original'])].itertuples():
        record=dict(dataset=row.dataset,file=row.file,url=row.url,
                    expected_sha256=row.sha256,expected_bytes=int(row.bytes))
        try:
            if row.dataset=='ctrpv2_original' and not args.include_large:
                response=requests.head(row.url,allow_redirects=True,timeout=(15,45))
                response.raise_for_status()
                record.update(status='HEAD_ONLY_NOT_BYTE_VERIFIED',final_url=response.url,
                              content_length=response.headers.get('Content-Length',''),
                              etag=response.headers.get('ETag',''))
            else:
                record.update(verify_stream(row))
        except requests.RequestException as error:
            record.update(status='RETRIEVAL_FAILED',error=str(error))
        records.append(record)
        print(json.dumps(record),flush=True)
    (ROOT/'work/public_identity_checks.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(fetch_antibody_definition()),flush=True)


if __name__=='__main__':
    main()
