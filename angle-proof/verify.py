"""Recompute the prices, check the strips, and account for every parameter."""
import json
import lzma
import multiprocessing
from pathlib import Path
import struct
import sys

import anchor
import cases
import check
import cover
import lines
from bounds import R

def main(workers):
    if not __debug__:raise RuntimeError("Assertions required")
    for j in (9,10,13,19):
        lines.panels(j)
    print("Score",lines.reference().d/2,flush=True)
    blocks={**dict.fromkeys(cover.fixed()),**dict(cover.moving())}
    seen={k:[] for k in blocks}
    with multiprocessing.get_context('fork').Pool(workers) as pool:
        special=pool.apply_async(through_equality)
        for count,(k,p) in enumerate(pool.imap_unordered(prove,records()),1):
            assert (blocks[k] is None)==(p is None)
            seen[k].append(p)
            if count%200==0:print(count,flush=True)
        seen['W',16,6,5].append(special.get())
    for k,p in blocks.items():
        assert covers(seen[k],p),k
    print("PASS",count,"ordinary strips plus equality for",len(blocks),"cases")

def through_equality():
    b=anchor.critical_data()
    r=b.base.ref
    lo,hi=7.865,7.91
    assert 8-(r.a+R('.048'))/r.d<R(lo)
    assert 8-(r.a-R('.048'))/r.d>R(hi)
    anchor.lift(b,25,20)
    check.verify(b)
    print("Equality checked",flush=True)
    return lo,hi

def prove(record):
    key,p,data=record
    try:
        cases.certify(key,data,p)
    except Exception as exc:
        raise ArithmeticError((key,p)) from exc
    return key,p

def covers(pieces,p):
    if p is None:return bool(pieces)
    left,right=p
    for a,b in sorted(pieces):
        if a<=left:left=max(left,b)
    return left>=right

def records():
    for file in sorted(Path("trials").glob("*.xz")):
        with lzma.open(file) as stream:
            while header:=stream.readline():
                k,p,x,y,tol,L,r,t,m,n=json.loads(header)
                assert 3<=x<=64 and 1<=n<=y<=64 and L<=256
                def row(size):
                    return struct.unpack(f"<{size}d",stream.read(8*size))
                data=x,y,tol,L,row(r),row(t),[row(n) for _ in range(m)]
                yield tuple(k),tuple(p) if p else None,data

if __name__=="__main__":
    main(int(sys.argv[1]) if len(sys.argv)>1 else 1)
