"""Audit PG(5,q) certificates without using the original code or discriminant test.

Run: python independent.py [path-to-supplement] [k]
Only dependency: NumPy. No writes. If k is omitted, check k=4. Use directions
1,2,5,6 for (q,k)=(7,4) and 0 through k-1 in all other cases.
"""
import sys
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
import numpy as np


def require(v, *reason):
    if not v:
        raise RuntimeError(reason)


def char(q):
    p = next(n for n in range(2,q+1) if q % n == 0)
    while q % p == 0:
        q //= p
    return p if q == 1 else None


@lru_cache(2)
def field(q):
    """Polynomial quotient via companion matrix, checked against a primitive generator."""
    p = char(q)
    if q == p:
        x = np.arange(q,dtype=np.int64)
        A = np.add.outer(x,x) % q
        M = np.multiply.outer(x,x) % q
    else:
        # Certificate format. Encoded polynomial constant coefficient first.
        mod = np.array({9:[1,0],25:[2,0],27:[1,2,0],49:[1,0],81:[2,1,0,0],
                        121:[1,0],125:[1,1,0],169:[2,0],243:[1,2,0,0,0]}[q],np.int64)
        d = len(mod)
        require(p**d == q, q,p,d)
        places = p ** np.arange(d,dtype=np.int64)
        vec = (np.arange(q)[:,None] // places) % p
        A = ((vec[:,None]+vec[None,:])%p) @ places
        X = np.eye(d,k=1,dtype=np.int64)
        X[-1,:] = -mod
        polys = np.stack([np.linalg.matrix_power(X,i) for i in range(d)])
        operators = np.einsum("rs,suv->ruv",vec,polys) % p
        M = ((vec @ operators) % p) @ places
    # Independent field check. A full multiplicative cycle excludes zero divisors.
    for g in range(2,q):
        log = np.full(q,-1,dtype=np.int64)
        v = 1
        for j in range(q-1):
            if log[v] >= 0 or not v: break
            log[v] = j
            v = M[v,g]
        if np.all(log[1:]>=0) and v==1: break
    else: raise ValueError(('no primitive element',q))
    require(np.array_equal(log[M[1:,1:]],np.add.outer(log[1:],log[1:])%(q-1)),q,'product')
    neg = (A==0).argmax(axis=1)
    S = A[:,neg]
    I = (M==1).argmax(axis=1)
    require(np.array_equal(np.diag(S),np.zeros(q)),q,'minus')
    require(np.all(M[np.arange(1,q),I[1:]]==1),q,'inverse')
    nu = int(np.flatnonzero(log[1:]%2)[0]+1)
    sq = M.diagonal()
    N = S[sq[:,None],M[nu,sq]]
    require(np.array_equal(np.bincount(N.flatten()),[1]+[q+1]*(q-1)),q,'norm fibers')
    return A,M,S,I,nu,N


def edges(q,t):
    # Enumerate by step l and starting ordinate y. Solve for x, not l.
    A,M,S,I,nu,N = field(q)
    ls = np.arange(1,q)
    ls = ls[ls<S[0,ls]]    # one of +/- l
    l = np.repeat(ls,q)
    y = np.tile(np.arange(q),len(ls))
    x = A[M[nu,M[t,y]],M[I[2],S[M[t,t],M[l,N[1,t]]]]]
    x1,y1 = A[x,l],A[y,M[l,t]]
    require(np.all(S[N[x1,y1],N[x,y]]==M[l,M[t,t]]),q,t,'non-secant')
    i,j = x*q+y,x1*q+y1
    require(len(np.unique(np.r_[i,j]))==q*(q-1),q,t,'not a matching')
    return i,j,l


def norm_image(q):
    # For z != 0, u = w/z in the quadratic extension. Tabulate all possible
    # pairs (N(u),N(u-1)), avoiding any quadratic character/discriminant formula.
    A,M,S,I,nu,N = field(q)
    seen = np.zeros((q,q),dtype=bool)
    seen[N,N[S[:,1],:]] = True
    require(seen.sum()==q*(q+1)//2,q,'norm ratio image size')
    return seen


def audit(q,root,k):
    A,M,S,I,nu,N = field(q)
    buf=(root/'certificates'/f'q{q}.bin').read_bytes()
    a=np.frombuffer(buf,dtype='<u2' if q>=256 else 'u1').astype(np.int64)
    require(1<=k<=q and len(a)==q*q+1+k and np.all((a>0)&(a<q)),q,'label representation')
    seen=norm_image(q)
    total=0
    T=(1,2,5,6) if (q,k)==(7,4) else range(k)
    for h,t in enumerate(T):
        i,j,l=edges(q,t)
        ratio=M[I[a[i]],a[j]]
        diff=M[I[a[i]],M[M[l,l],a[q*q+1+h]]]
        require(not seen[ratio,diff].any(),q,t,'collinear triple')
        # Adversarial control. Pick a nonzero u with N(u-1)=diff[0] and
        # change exactly one neighbor label to N(u) a. Require detection.
        forged=a.copy()
        r=int(np.flatnonzero(seen[1:,diff[0]])[0]+1)
        forged[j[0]]=M[r,a[i[0]]]
        require(forged[j[0]]!=a[j[0]] and seen[M[I[forged[i]],forged[j]],diff].sum()==1,
                q,t,'forgery undetected')
        total+=len(l)
    return q, char(q), nu, k, total, len(a)*(q+1), sha256(buf).hexdigest()


if __name__ == '__main__':
    ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    fields=[q for q in range(7,263,2) if char(q)]
    require({f.name for f in (ROOT/'certificates').glob('*.bin')}=={f'q{q}.bin' for q in fields},
            'wrong set of certificates')
    rows=[audit(q,ROOT,int(sys.argv[2]) if len(sys.argv)>2 else 4) for q in fields]
    print('q,p,nu,k,base_triples,size,sha256')
    for row in rows: print(*row,sep=',')
    print('# PASS:',len(rows),'fields,',sum(r[4] for r in rows),'base triples,',sum(r[3] for r in rows),'forgery tests.')
