# SPDX-License-Identifier: MIT
"""Copy a local, isotropic tifxyz patch onto an adjacent sheet in a binary NRRD mask."""
import argparse
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
import uuid

def read_mask(path):
    with path.open("rb") as f:
        if f.readline(16).strip() not in (b"NRRD0004", b"NRRD0005"):
            raise ValueError("Expected NRRD0004 or NRRD0005")
        fields = {}
        for _ in range(128):
            line = f.readline(4096)
            if not line or not line.endswith(b"\n"):
                raise ValueError("Bad NRRD header")
            if not line.strip():
                break
            if not line.startswith(b"#"):
                key, value = line.decode("ascii").strip().lower().split(":",1)
                fields[key.strip()] = value.strip()
        else:
            raise ValueError("NRRD header too long")
        if fields.get("dimension") != "3" or fields.get("type") not in ("uchar","unsigned char","uint8","uint8_t"):
            raise ValueError("Expected one unsigned byte per voxel in 3D")
        if any(k in fields for k in ("data file","datafile","byte skip","line skip","byteskip","lineskip")):
            raise ValueError("Expected a single attached NRRD without skips")
        shape = tuple(map(int, fields["sizes"].split()))
        count = math.prod(shape)
        if len(shape)!=3 or min(shape)<1 or max(shape)>65536 or count>256*1024**2:
            raise ValueError("Invalid shape or more than 256 MiB of voxels")
        if fields["encoding"] in ("gz","gzip"):
            with gzip.GzipFile(fileobj=f) as z:
                mask = z.read(count+1)
        elif fields["encoding"] == "raw":
            mask = f.read(count+1)
        else:
            raise ValueError("Expected raw or gzip NRRD")
        if len(mask)!=count:
            raise ValueError("Incorrect number of voxels")
        return shape,mask

def run(binary,source,mask,side,destination):
    if destination.exists() or destination.is_symlink():
        raise ValueError("Output must be a new directory")
    data = json.loads((source/"meta.json").read_bytes())
    if data.get("components") or data.get("transform"):
        raise ValueError("Use a single grid already in mask coordinates")
    sx,sy = map(float,data["scale"])
    if not (0<sx<=1/15 and math.isfinite(sx) and math.isclose(sx,sy,rel_tol=1e-6)):
        raise ValueError("Expected equal coarse scales of at most 1/15 pixel per voxel")
    shape,payload = read_mask(mask)
    status = subprocess.run([binary.resolve(),source,destination,side,str(1/sx),*map(str,shape)],
                            input=payload,check=False).returncode
    if status==2 and not destination.exists():
        return 2
    if status!=0:
        raise RuntimeError(f"Projection failed ({status})")
    obj = dict(format="tifxyz",type="seg",uuid=str(uuid.uuid4()),scale=[sx,sy],
               source="first-span",direction=side)
    with (destination/"meta.json").open("x") as f:
        json.dump(obj,f,indent=2)
    return 0

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("mask",type=Path)
    parser.add_argument("side",choices=("in","out"))
    parser.add_argument("destination",type=Path)
    parser.add_argument("--binary",type=Path,default=Path(__file__).resolve().parent/"build/first_span")
    args=parser.parse_args()
    try:
        sys.exit(run(**vars(args)))
    except (OSError,EOFError,KeyError,TypeError,ValueError,RuntimeError) as error:
        parser.exit(1,f"{error}\n")
