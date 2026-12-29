"""Specification of the finite cover."""
from itertools import combinations_with_replacement as pairs

labels=(0,1,2,3,4,7,'A',6,5)

def fixed():
    yield 'R',None
    for s in labels:yield 'V',s
    for s in 'TSLZ':yield 'X',s
    for a,b in pairs(range(1,29),2):
        for l in ('TSLZ' if a<28 else 'R'):
            for r in ('TSLZ' if b<28 else 'R'):
                if a==b and l>r:continue
                if a==b==1 and r=='T' and l in 'SL':continue
                if (a,b,l,r)!=(5,6,'T','T'):yield 'P',a,b,l,r

def moving():
    for l,r in pairs((None,)+labels,2):
        if l is None:
            for n in ((18,) if r is None else range(9,32)):
                yield ('W',n,l,r),((7.9921875,8) if n==9 else (8,9))
        else:
            for n in range(45):
                k=('W',n,l,r) if (n,l,r)!=(15,5,5) else ('W',15,'K','K')
                h=min(22,n-1)
                if l==r:h=(n-1)/2
                yield k,((max(0,n-23),h) if n>1 else None)
