"""Optional. python verify_source.py path/to/1-s2.0-S0926337326015432-mmc1.docx"""
from pathlib import Path
from zipfile import ZipFile
import csv, math, hashlib, sys, re, xml.etree.ElementTree as ET
path=Path(sys.argv[1])
print("Source SHA256",hashlib.sha256(path.read_bytes()).hexdigest())
with ZipFile(path) as f:
    root=ET.fromstring(f.read('word/document.xml'))
table=root.find('.//{*}tbl')
values=[[''.join(t.itertext()).strip() for t in tr.findall('{*}tc')] for tr in table.findall('{*}tr')][1:]
txt=' '.join(''.join(p.itertext()) for p in root.findall('.//{*}p'))
txt=re.sub(r'\s+','',txt).replace('−','-')
pairs=re.findall(r'(\d+)nm-(\d+)mW·cm-2',txt)
assert '9.07cm-2' in txt and '7200s' in txt
inputs=list(csv.reader(open(Path(__file__).with_name('inputs.csv'))))[1:7]
def sci(s):return float(s.replace('×10','e').replace('−','-'))
assert len(inputs)==len(values)==6
for (nm,n,N),(_,w,I,A,t,m,c,_) in zip(values,inputs):
    assert nm==w and (w,I) in pairs and t=='7200' and A=='9.07'
    assert math.isclose(sci(n)*1e6,float(m),rel_tol=1e-12)
    assert math.isclose(sci(N),float(c),rel_tol=1e-12)
    print(w,'nm verified')
print('Area interpreted as cm². Printed unit is inverse square centimetres.')
