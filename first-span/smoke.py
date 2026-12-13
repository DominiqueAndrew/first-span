# SPDX-License-Identifier: MIT
"""Offline file-format and tracing smoke test. This flat phantom is not study evidence."""
from pathlib import Path
import gzip
import json
import struct
import sys
import tempfile
from first_span import run

def write_plane(file, values):
    # Single uncompressed IEEE float strip, 6 columns by 6 rows.
    fields=[(256,4,6),(257,4,6),(258,3,32),(259,3,1),(262,3,1),
            (273,4,8),(277,3,1),(278,4,6),(279,4,144),(339,3,3)]
    data=struct.pack("<2sHI36fH",b"II",42,152,*values,len(fields))
    data+=b"".join(struct.pack("<HHII",tag,kind,1,n) for tag,kind,n in fields)
    file.write_bytes(data+b"\0\0\0\0")

def depths(file):
    data=file.read_bytes()
    if data[:4]!=b"II*\0":
        raise ValueError("The smoke check requires little-endian TIFFs")
    i=struct.unpack_from("<I",data,4)[0]
    n=struct.unpack_from("<H",data,i)[0]
    tags={t:v for t,_,_,v in struct.iter_unpack("<HHII",data[i+2:i+2+12*n])}
    return [z for z in struct.unpack_from("<36f",data,tags[273]) if z>=0]

if __name__=="__main__":
    binary=Path(sys.argv[1]) if len(sys.argv)>1 else Path("build/first_span")
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        src=root/"source"
        src.mkdir()
        (src/"meta.json").write_text(json.dumps(dict(format="tifxyz",scale=[.05,.05])))
        for k,values in zip("xyz",[[12+20*(i%6) for i in range(36)],
                                  [12+20*(i//6) for i in range(36)],[32]*36]):
            write_plane(src/(k+".tif"), values)
        f=root/"mask.nrrd"
        def write_mask(amp):
            header=b"NRRD0005\ntype: uint8\ndimension: 3\nsizes: 128 128 64\nencoding: gzip\n\n"
            buf=b"".join(bytes([amp if z in (11,12,13,31,32,33,51,52,53) else 0])*128**2 for z in range(64))
            f.write_bytes(header+gzip.compress(buf))
        for amp in (1,255):
            write_mask(amp)
            for side,expected in [("out",52),("in",12)]:
                target=root/(side+str(amp))
                result=run(binary,src,f,side,target)
                vals=depths(target/"z.tif")
                if result!=0 or len(vals)!=36 or max(abs(v-expected) for v in vals)>.0001:
                    raise RuntimeError((side,expected,vals))
        write_mask(0)
        if run(binary,src,f,"out",root/"blank")!=2 or (root/"blank").exists():
            raise RuntimeError("Empty mask should be refused")
        try:
            run(binary,src,f,"in",src)
        except ValueError:
            pass
        else:
            raise RuntimeError("Source overwrite was not refused")
        print("Passed both directions at both amplitudes, blank refusal and overwrite protection.")
