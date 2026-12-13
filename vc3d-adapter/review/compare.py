"""Reproduce one ordinary, paired Copy Neighbor test. Python 3.10+ standard library. No network."""
import argparse, gzip, hashlib, json, os, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def read(f):return json.loads(f.read_bytes())
def save(f,x):
    with f.open('x') as w:json.dump(x,w,indent=2,sort_keys=True,allow_nan=False)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def require(ok,message):
    if not ok:raise ValueError(message)
def decode(f,meta,count):
    require(sha(f)==meta['sha256'],'Incorrect NRRD object or digest')
    buf=gzip.decompress(f.read_bytes().split(b'\n\n',1)[1])
    require(len(buf)==count*256**3,'Incorrect NRRD size')
    return buf
def seeds(s,grid):
    return dict(mode='seed',step_size=s,normal_grid_path=str(grid),thread_limit=1,generations={4:16,20:8}[s],
              min_area_cm=0,voxelsize=7.91,cache_size=64000000,x_min=0,x_max=255,y_min=0,y_max=255,z_min=0,z_max=255)
def options(s,arm,direction,grid):
    c=read(ROOT/f'test-grown-{s}.json')
    sett=dict(mode='gen_neighbor',neighbor_max_distance=52,neighbor_min_clearance=4,neighbor_fill=True,
         neighbor_interp_window=5,neighbor_spike_window=2,generations=2,neighbor_auto_scale=False,
         voxelsize=7.91,thread_limit=1,cache_size=64000000)
    x=sett|c['overrides']|c['arms'][arm]['params']|dict(neighbor_dir=direction,normal_grid_path=str(grid))
    x['refine']['normal_grid_path']=str(grid)
    return x
def call(cmd,log,stdin=b'',may_refuse=False):
    env=os.environ.copy()
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENCV_FOR_THREADS_NUM'):env[key]='1'
    with log.open('xb')as f:
        rc=subprocess.run(list(map(str,cmd)),input=stdin,env=env,stdout=f,stderr=subprocess.STDOUT,timeout=600,check=False).returncode
    if rc==0:return True
    if may_refuse and rc==1 and log.read_text().rstrip().endswith('ERROR: No valid neighboring surface found. Nothing was saved.'):return False
    raise RuntimeError('See '+str(log))
def run(a):
    table=read(ROOT/'sources.json')
    b=a.block;s=a.pitch;d=a.dest.resolve()
    m=table['blocks'][b]
    seed=m['source'][str(s)]['seed']
    mask=decode(a.semantic,m['semantic'],1)
    require(not d.exists(),'Choose a new output directory')
    d.mkdir(parents=True)
    for k in (1,255):
        call([a.fixture,d/str(k),k],d/f'mask-{k}.log',mask)
    grid=d/'normals';vol=d/'255/volume'
    call([a.normals,'generate','-i',d/'1/volume','-o',grid,'--threshold',1,'--spiral-step',s,'--preview-every',0,
          '--io-threads',1,'--verify-grid-save','--metrics-json',d/'normals.json'],d/'normals.log')
    cfg=d/'seed.json';save(cfg,seeds(s,grid))
    name=f'g0_step{s}';src=d/name
    call([a.release,'--volume',vol,'--target-dir',src,'--params',cfg,'--segment-name',name,'--rng-seed',12182026,'--seed',*seed],d/'seed.log')
    rows=[]
    for direction in ['in','out']:
        row=dict(cube=b,name=name,source=str(src),sign=direction,step=s,outputs={})
        key=f'{b}/{name}/{direction}/'
        for arm in sorted(['release','off','on'],key=lambda k:hashlib.sha256((key+k).encode()).digest()):
            work=d/direction/arm;out=work/'out';out.mkdir(parents=True)
            cfg=work/'params.json';save(cfg,options(s,arm,direction,grid))
            ok=call([a.release if arm=='release'else a.candidate,'--volume',vol,'--target-dir',out,
                '--params',cfg,'--resume',src,'--rng-seed',12182026],work/'console.log',may_refuse=arm=='on')
            meshes=list(out.glob('*/meta.json'))
            require(len(meshes)==int(ok) and (ok or not any(out.iterdir())),'Unexpected output layout')
            row['outputs'][arm]=str(meshes[0].parent) if ok else None
        rows.append(row)
    save(d/'cases.json',rows)
    save(d/'seal.json',{str(f.relative_to(d)):sha(f) for f in d.rglob('*') if f.is_file()and f.suffix in ('.tif','.json')})
    print('Both directions saved. Run the grade subcommand on this directory.')
def grade(a):
    d=a.dest.resolve()
    for k,v in read(d/'seal.json').items():require(sha(d/k)==v,'Changed prediction '+k)
    f=d/'cases.json';b=read(f)[0]['cube']
    ref=decode(a.instance,read(ROOT/'sources.json')['blocks'][b]['instance'],2)
    out=d/'grade.json'
    call([a.through,f,out],d/'grade.log',ref)
    for method in ('release','off','on'):
        vals=[r['scores'][method]for r in read(out)]
        q=lambda k:sum(row[k]for row in vals)
        print(method,'correct area %',round(100*q('solid_area')/q('area'),3) if q('area') else 'unscorable',
            'wrong',int(q('wrong')),'miss',int(q('M')),'out of',int(q('eligible')),'probes')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(required=True)
    r=sub.add_parser('predict');g=sub.add_parser('grade')
    r.set_defaults(fn=run);g.set_defaults(fn=grade)
    r.add_argument('--block',default='10192_03024_05072')
    r.add_argument('--pitch',choices=(4,20),default=4,type=int)
    for p,fields in [(r,['fixture','normals','release','candidate','semantic','dest']),(g,['through','instance','dest'])]:
        for k in fields:p.add_argument('--'+k,type=Path,required=True)
    a=cli.parse_args();a.fn(a)
