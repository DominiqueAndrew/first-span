"""Check the share folder and recompute the blinded, block-level decision without third-party libraries."""
from pathlib import Path
import csv,json,statistics as st,hashlib,sys,math
base=Path(__file__).resolve().parents[1]
def require(c,why):
    if not c:raise ValueError(why)
def verify():
    files=set()
    for l in (base/'SHA256SUMS').read_text().splitlines():
        h,p=l.split('  ',1)
        require(not Path(p).is_absolute()and '..'not in Path(p).parts and p not in files,p)
        require(hashlib.sha256((base/p).read_bytes()).hexdigest()==h,p)
        files.add(p)
    print('Verified',len(files),'files')
    records=list(csv.DictReader((base/'measurements/blocks.csv').read_text().splitlines()))
    for pitch in ('4','20'):
        view=json.loads((base/f'measurements/test-grown-{pitch}.json').read_text())[pitch]
        scores={}
        for r in records:
            if r['pitch']==pitch and r['direction']=='combined' and int(r['eligible_probes']):
                require(r['arm']not in scores.setdefault(r['block'],{}),'duplicate row')
                scores[r['block']][r['arm']]=r
        require(len(scores)==len(view['blocks']),'location count')
        passed=[]
        for basearm in ['release','off']:
            def dif(k):
                v=[float(b['on'][k])-float(b[basearm][k])for b in scores.values()]
                require(abs(st.mean(v)-view['deltas'][basearm][k]['mean'])<1e-7,'field mean')
                return v
            v=dif('area');wins=sum(d>1e-9 for d in v)
            ok=len(v)>=10 and st.mean(v)>=5 and 5*wins>=3*len(v) and st.mean(dif('wrong'))<=0
            ok=ok and all(st.mean(dif(t))>0 for t in ['connected','exact','alt'])
            passed.append(ok)
            print(pitch,basearm,round(st.mean(v),3),'pp',wins,'/',len(v),'wins')
        require(all(passed)==view['passed'],'gate result')
        print('Meets study criterion',all(passed))
if __name__=='__main__':verify()
