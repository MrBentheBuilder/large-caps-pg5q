"""Standalone checker. No imports from the search code or third-party modules.
Use python certify.py (without -O)."""
from math import isqrt
from pathlib import Path
from itertools import product
if not __debug__: raise SystemExit('Run with assertions enabled')

def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))

def field(q,p):
    # Include the first monic irreducible chosen in lift.py, leading 1 implicit.
    mods={9:[1,0],25:[2,0],27:[1,2,0],49:[1,0],81:[2,1,0,0],
          121:[1,0],125:[1,1,0],169:[2,0],243:[1,2,0,0,0]}
    if q==p:
        A=[[(i+j)%p for j in range(p)] for i in range(p)]
        M=[[(i*j)%p for j in range(p)] for i in range(p)]
    else:
        f=mods[q]
        D=len(f)
        assert p**D==q
        def add(i,j):
            return sum(((i//p**h+j//p**h)%p)*p**h for h in range(D))
        A=[[add(i,j) for j in range(q)] for i in range(q)]
        # Repeated multiplication by the indeterminate in the quotient ring.
        shifts=[add(i*p,sum((-a*(i//p**(D-1))%p)*p**h for h,a in enumerate(f))) for i in range(q)]
        M=[]
        for i in range(q):
            row=[0]
            for _ in range(D):
                block=row[:]
                for _ in range(p-1):
                    block=[A[j][i] for j in block]
                    row.extend(block)
                i=shifts[i]
            M.append(row)
    # Every nonzero ring element acts bijectively, hence this is a field.
    assert all(len(set(row))==q for row in M[1:])
    neg=[row.index(0) for row in A]
    S=[[row[v] for v in neg] for row in A]
    sq=[M[i][i] for i in range(q)]
    nu=next(t for t in range(q) if t not in sq)
    return A,S,M,sq,nu

def check(q,p):
    A,S,M,sq,nu=field(q,p)
    ss=set(sq)-{0}
    path=Path(__file__).parent/'certificates'/f'q{q}.bin'
    data=path.read_bytes()
    w=1 if q<256 else 2
    k=4
    assert len(data)==w*(q*q+1+k)
    radii=[int.from_bytes(data[i:i+w],'little') for i in range(0,len(data),w)]
    assert all(0<t<q for t in radii)
    n=0
    for h,t in enumerate((1,2,5,6) if q==7 else range(k)):
        # Enumerate lines by their intersection with the plane x=0.
        lines={}
        for x,y in product(range(q),repeat=2):
            z=S[sq[x]][M[nu][sq[y]]]
            key=(S[y][M[x][t]],S[z][M[x][sq[t]]])
            lines.setdefault(key,[]).append((x,radii[x*q+y]))
        for ab in lines.values():
            if len(ab)==1: continue
            (x,a),(y,b)=ab
            c=M[sq[S[x][y]]][radii[q*q+1+h]]
            # Symmetric form of the discriminant.
            u=A[A[sq[a]][sq[b]]][sq[c]]
            v=A[A[M[a][b]][M[b][c]]][M[c][a]]
            assert S[u][A[v][v]] in ss, (q,t,x,y)
            n+=1
    assert n==k*q*(q-1)//2
    return n

if __name__=='__main__':
    fields={p**j:p for p in range(3,263,2) if prime(p)
            for j in range(1,6) if 7<=p**j<263}
    assert 3**6>263 and len(fields)==61
    total=0
    print('q,prime,k,triples,cap_size,comparison')
    for q,p in sorted(fields.items()):
        n=check(q,p)
        k=4
        print(q,p,k,n,(q+1)*(q*q+1+k),(q+1)*(q*q+3),sep=',')
        total+=n
    print(f'# PASS: {len(fields)} fields, {total} base triples')
