"""Direct collinearity test from coordinates for small fields. Requires NumPy.
No use of the norm or base graph in the test, only finite field arithmetic.
"""
import numpy as np
from lift import Field
import sys
if not __debug__: raise SystemExit('Run with assertions enabled')

def check(K,pts):
    q=K.q
    assert len(pts)==len(set(pts))
    assert all(len(x)==6 and all(0<=a<q for a in x)
               and next(a for a in x if a)==1 for x in pts)
    M,S,I=[np.asarray(T,dtype=np.int64) for T in (K.mul,K.sub,K.inv)]
    P=np.asarray(pts,dtype=np.int64)
    powers=np.array([q**i for i in range(6)],dtype=np.int64)
    for i,row in enumerate(P[:-2]):
        pivot=np.flatnonzero(row)[0]
        Y=P[i+1:]
        V=S[Y,M[Y[:,pivot,None],row]]
        Z=V[np.arange(len(Y)),np.argmax(V!=0,axis=1)]
        assert (Z!=0).all()
        ids=M[I[Z,None],V]@powers
        if np.unique(ids).size!=len(ids): raise ValueError(f"Repeated direction at row {i+1}")
    print(f"q={q} n={len(pts)} pairs={len(pts)*(len(pts)-1)//2} triples=0")

if __name__=='__main__':
    with open(sys.argv[2]) as f:
        check(Field(int(sys.argv[1])),[tuple(map(int,s.split())) for s in f])
