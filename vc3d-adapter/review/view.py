# SPDX-License-Identifier: GPL-3.0-or-later
"""Build a private inspection page using two local graded trials. No network or upload."""
from pathlib import Path
import argparse
import base64
import gzip
import hashlib
import json
import subprocess
import tempfile

root=Path(__file__).resolve().parent
catalog=json.loads((root/'sources.json').read_bytes())
block='10192_03024_05072'
def pct(num,den):
    return 100*num/den if den else None

def build(a):
    if a.out.exists():
        raise ValueError("Choose a new output file")
    channels={}
    info=dict(block=block,sample="Local review",revision=catalog["revision"],trim=[40,255],
              centers={"20":dict(axis=1,slice=[117,143,102]),"4":dict(axis=1,slice=[114,139,117])},
              hashes={},scores={})
    for k in ("semantic","instance","intensity"):
        path=getattr(a,k)
        obj=catalog["blocks"][block][k]
        if path.stat().st_size!=obj["bytes"]:
            raise ValueError("Incorrect NRRD size for "+k)
        data=path.read_bytes()
        if hashlib.sha256(data).hexdigest()!=obj["sha256"]:
            raise ValueError("Incorrect NRRD digest for "+k)
        compressed=data.split(b"\n\n",1)[1]
        channels[k]=base64.b64encode(compressed).decode("ascii")
        info["hashes"][k]={"object":obj["sha256"]}
        if k=="intensity":
            raw=gzip.decompress(compressed)
    index={}
    for step,trial in [(4,a.fine),(20,a.coarse)]:
        seal=json.loads((trial/"seal.json").read_bytes())
        for rel,expected in seal.items():
            file=(trial/rel).resolve()
            if not file.is_relative_to(trial.resolve()) or hashlib.sha256(file.read_bytes()).hexdigest()!=expected:
                raise ValueError("Trial has changed. Regenerate it before visual review.")
        cases=json.loads((trial/"cases.json").read_bytes())
        grades=json.loads((trial/"grade.json").read_bytes())
        if len(cases)!=2 or len(grades)!=2:
            raise ValueError("Expected both directions")
        for side in ("in","out"):
            row,=[c for c in cases if c["sign"]==side]
            grade,=[g for g in grades if g["sign"]==side]
            if not (row["cube"]==grade["cube"]==block and row["step"]==grade["step"]==step):
                raise ValueError("Incorrect block or grid spacing")
            def item(path):
                if not path:
                    return None
                folder=Path(path).resolve()
                for name in ("x.tif","y.tif","z.tif","meta.json"):
                    if str((folder/name).relative_to(trial.resolve())) not in seal:
                        raise ValueError("Missing surface hash")
                return dict(step=step,path=str(folder))
            index[f"{step}-source"]=item(row["source"])
            key=f"{step}-{side}"
            info["scores"][key]={}
            for arm in ("release","on"):
                index[key+"-"+arm]=item(row["outputs"][arm])
                s=grade["scores"][arm]
                info["scores"][key][arm]=dict(eligible=s["eligible"],panels=s["panels"],correct=s["perfect"],
                                              wrong=s["wrong"],missing=s["M"],area=pct(s["solid_area"],s["area"]))
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/"index.json"
        dst=Path(tmp)/"meshes.json"
        src.write_text(json.dumps(index))
        subprocess.run([a.atlas.resolve(),src,dst],input=raw,check=True,timeout=120)
        meshes=json.loads(dst.read_bytes())
    payload=json.dumps(dict(info=info,channels=channels,meshes=meshes),separators=(",",":"),allow_nan=False)
    page=(root/"review.html").read_text().replace("@@EVIDENCE@@",payload.replace("<",r"\u003c"))
    with a.out.open("x") as f:
        f.write(page)
    print("Keep this file local. It contains the supplied scan and labels.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("semantic","instance","intensity","coarse","fine","atlas","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    build(parser.parse_args())
