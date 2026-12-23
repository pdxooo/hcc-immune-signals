"""Prepare local directories and recover the original public inputs by versioned DOI."""
from pathlib import Path
import argparse, hashlib, shutil, urllib.request, zipfile
P=Path(__file__).resolve().parent
ARCHIVES={'Additional_file_11_Analysis_code.zip':'4b9a5d3b5805e51f3636ef9846f6fb11f800ceb2c61f2e72d8a4ec732976bb32',
          'Additional_file_12_Data_S1_S2.zip':'2f081b7d182f5bb6284bce76b4d843fe337fe1e3c611e8325cd1ba2ab5453b69'}
def unpack(name,expected,cache):
    a=cache/name
    if not a.is_file():
        src='https://zenodo.org/records/23551489/files/'+name+'?download=1'
        with urllib.request.urlopen(src,timeout=180) as f:data=f.read()
        if hashlib.sha256(data).hexdigest()!=expected: raise ValueError('Unexpected content: '+name)
        a.write_bytes(data)
    if hashlib.sha256(a.read_bytes()).hexdigest()!=expected: raise ValueError('Checksum mismatch: '+name)
    dest=(P/'original').resolve()
    with zipfile.ZipFile(a) as z:
        for n in z.namelist():
            if n.endswith('/'):continue
            if name.startswith('Additional_file_12'):
                if not n.startswith('Data_S2/results/'):continue
                sub=n[len('Data_S2/'):]
            else:sub=n
            f=(dest/sub).resolve()
            if not f.is_relative_to(dest):raise ValueError('Archive path outside original')
            if f.exists() and f.read_bytes()!=z.read(n):raise ValueError('Local changes: '+sub)
            if not f.exists():
                f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes(z.read(n))
    print('Verified and unpacked',name)
def prepare():
    for name in ['downloads','output','original/data/genesets','01_raw_data/public_metadata','analysis/revision/analysis','analysis/revision/figures']:
        (P/name).mkdir(exist_ok=True,parents=True)
    for name in ['Biology_Phase1_20261212','Biology_Additional_20261212','Biology_MLI_20261212','bjc_computational_strengthening_20261028','public_ici_axes_20261107','pretreatment_ici_application_20261107']:
        for sub in ['inputs','results','local','checks','sources']:
            (P/'analysis'/name/sub).mkdir(exist_ok=True,parents=True)
    for n,h in ARCHIVES.items():unpack(n,h,P/'downloads')
    f=P/'original/data/genesets/genes.txt'
    if not f.exists():shutil.copyfile(P/'sources/markers.tsv',f)
    if f.read_bytes()!=(P/'sources/markers.tsv').read_bytes():raise ValueError('Check marker definitions')
    print('Original figure inputs and survival tables are ready.')
if __name__=='__main__':prepare()
