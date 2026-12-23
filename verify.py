"""Verify the release without installing scientific packages."""
import ast, csv, hashlib, math, xml.etree.ElementTree as ET, zipfile
from pathlib import Path
p=Path(__file__).resolve().parent
def read(q):return q.read_text(encoding='utf-8-sig')
def rows(s):
 with (p/'sources'/s).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def check(q,h):
 if hashlib.sha256(q.read_bytes()).hexdigest()!=h:raise ValueError('Checksum mismatch: '+q.name)
for s in read(p/'CHECKSUMS.sha256').splitlines():
 h,n=s.split('  ',1)
 check(p/n,h)
 if n.endswith('.py'):ast.parse(read(p/n))
for d in rows('source-checksums.csv'):
 if d['file'].endswith('.py'):check(p/'analysis/revision/code'/d['file'],d['sha256'])
for i,n in [(10,40),(11,18),(12,25)]:
 with zipfile.ZipFile(p/'tables'/f'Table S{i}.xlsx') as z:
  assert z.testzip() is None
  sheets=ET.fromstring(z.read('xl/workbook.xml')).find('{*}sheets')
  assert len(sheets)==n,(i,len(sheets))
f=[x for x in rows('Followup.csv') if x['years']=='3']
assert len(f)==4 and [sum(int(x[k]) for x in f) for k in ['n','deaths']]==[835,281]
a=[x for x in rows('Inclusion.csv') if x['original'].lower() in ('true','1')]
assert len(a)==45 and sum(float(x['fraction'])>=.8 for x in a)==20
b=[x for x in rows('Omit genes.csv') if x['feature']=='Myeloid_checkpoint_composite' and x['rule']=='strict']
assert [round(float(x['delta']),2)for x in b]==[.52,-.04,-.09,.01]
assert len(rows('Figure4-H.csv'))==25
os=next(d for d in rows('OS summary.csv') if d['term']=='L' and d['outcome']=='OS' and d['population']=='four')
assert [round(float(os[k]),2)for k in ['DL_HR','mHK_lo','mHK_hi']]==[.81,.65,1.02]
print('Checksums, code syntax, study tables and selected aggregate results passed.')
