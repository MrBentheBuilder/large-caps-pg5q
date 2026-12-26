"""Reconstruct the original set algebraically, then check possible full blocks."""
from pathlib import Path
from itertools import combinations,product
import hashlib
if not __debug__: raise SystemExit('Run with assertions enabled')

def original():
    p=11
    def norm(v):
        i=pow(next(a for a in v if a%p),-1,p)
        return tuple(a*i%p for a in v)
    raw=(Path(__file__).parent/'cap_pg511_1563.txt').read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(raw).hexdigest()=='62bbdf8fe77cff3a380a0a7394fc263e996185593bab89aa6448ca9e3d95ca34'
    transformed=set()
    for row in raw.splitlines():
        a,b,c,d,e,f=map(int,row.split())
        transformed.add(norm((a-9*c+f,b,c,3*(d-6*c+2*f),6*e,f)))
    F=range(p)
    big=[(2*u*u%p,u,u) for u in range(1,p)]+[(1,8,10),(1,10,8)]
    small0=[(0,1),(0,3),(6,4),(4,5),(6,9)]
    small1=[(1,9),(10,9),(5,2),(9,4),(4,6)]
    generated={norm((x+6*b*b,b,1,y+6*e*e*pow(r,-1,p),e,r))
               for r,x,y in big for b,e in product(F,repeat=2)}
    generated.update(norm((x+6*b*b,b,1,y,0,0)) for x,y in small0 for b in F)
    generated.update(norm((x,0,0,y+6*e*e,e,1)) for x,y in small1 for e in F)
    generated.add(norm((1,0,0,3,0,0)))
    assert len(generated)==1563 and generated==transformed
    print("Original set reconstructed exactly: 12*121 + 10*11 + 1 = 1563")

def possible(p):
    # For each prime p, test all extra full blocks against all pairs of
    # core blocks with distinct slopes. Survivors are only candidates.
    F=range(p)
    squares={i*i%p for i in F}
    n=next(i for i in F if i not in squares)
    core={(n*i*i%p,i,i) for i in range(1,p)}
    def survivor(r,a,b):
        h=r*pow(n,-1,p)%p
        for u,v in combinations(range(1,p),2):
            d=2*(h-u*u)*(v*v-h)*(u+v)%p
            if not d:continue
            if (d*((u+v)*a-u*v-h))%p in squares and (r*d*((u+v)*b-u*v-h))%p in squares:
                return False
        return True
    return [(r,a,b) for r in range(1,p) for a,b in product(F,repeat=2)
            if (r,a,b) not in core and survivor(r,a,b)]

if __name__=='__main__':
    original()
    for p in [7,11,13,17,19,23,29,31,37,41,43,47]:
        result=possible(p)
        if p==11:assert (1,8,10) in result and (1,10,8) in result
        print('p =',p,'extra full blocks surviving the distinct-slope test:',len(result))
