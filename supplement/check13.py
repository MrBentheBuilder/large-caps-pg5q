"""Independent check of the separate five-direction example at q = 13.
Only NumPy is needed. All tests use integer arithmetic and are active under -O.
"""
from pathlib import Path
from itertools import product
import numpy as np

root=Path(__file__).resolve().parent
q=13
def require(ok,reason):
    if not ok: raise ValueError(reason)

def reconstruct():
    labels=list((root/'five13.bin').read_bytes())
    require(len(labels)==175 and min(labels)>0 and max(labels)<q,'labels')
    require(labels[-6:]==[1]*6,'labels at infinity')
    groups=[[] for _ in range(q)]
    for x,y in product(range(q),repeat=2):
        groups[(x*x-2*y*y)%q].append((x,y))
    base=[(1,x,y,(x*x-2*y*y)%q) for x,y in product(range(q),repeat=2)]
    base.append((0,0,0,1))
    base.extend((0,1,t,t*t%q) for t in range(5))
    return {p+z for p,a in zip(base,labels,strict=True) for z in groups[a]}

def check():
    pts=np.loadtxt(root/'cap_pg513_2450.txt',dtype=np.int64)
    require(pts.shape==(2450,6) and set(map(tuple,pts))==reconstruct(),'coordinate set')
    weights=q**np.arange(5,-1,-1,dtype=np.int64)
    inv=np.array([0]+[pow(a,-1,q) for a in range(1,q)])
    def ids(rows):
        first=rows[np.arange(len(rows)),np.argmax(rows!=0,axis=1)]
        require(first.all(),'zero vector')
        return (rows*inv[first,None]%q)@weights
    cap=np.zeros(q**6,dtype=bool)
    cap[ids(pts)]=True
    require(cap.sum()==len(pts),'duplicate')
    covered=cap.copy()
    pairs=0
    # The other q-1 points of each projective line are P + t Q with t nonzero.
    multiple=pts[:,None,:]*np.arange(1,q)[None,:,None]%q
    for j in range(1,len(pts)):
        line_ids=ids(((pts[j]+multiple[:j])%q).reshape(-1,6))
        require(not cap[line_ids].any(),'collinear triple')
        covered[line_ids]=True
        pairs+=j
    require(covered.sum()==(q**6-1)//(q-1),'incomplete')
    print('points',len(pts),'secants',pairs,'collinear triples',0,'covered',int(covered.sum()),'COMPLETE')

if __name__=='__main__': check()

