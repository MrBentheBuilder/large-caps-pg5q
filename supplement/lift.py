"""Construct and certify caps in PG(5,q). Python >=3.10, no dependencies.
Field elements are polynomials encoded as little-endian base-p integers.
"""
from itertools import product
from math import isqrt
from functools import lru_cache
import random

class Field:
    def __init__(self,q,primitive=False):
        if q<3 or q%2==0: raise ValueError("Expected an odd prime power")
        p=next((d for d in range(3,isqrt(q)+1,2) if q%d==0),q)
        e=1
        while p**e<q: e+=1
        if p**e!=q: raise ValueError("Not a prime power")
        self.q,self.p,self.e=q,p,e
        F=range(q)
        self.mod=None
        if e==1:
            self.add=[[(x+y)%p for y in F] for x in F]
            self.mul=[[(x*y)%p for y in F] for x in F]
        else:
            def digits(x,d): return [(x//p**i)%p for i in range(d)]
            def pack(a): return sum(x%p*p**i for i,x in enumerate(a))
            def reduce(a,f):
                a=a[:]
                for j in range(len(a)-1,len(f)-2,-1):
                    for i in range(len(f)-1):
                        a[j-len(f)+1+i]=(a[j-len(f)+1+i]-a[j]*f[i])%p
                return a[:len(f)-1]
            def monic(d):
                return (digits(t,d)+[1] for t in range(1,p**d) if t%p)
            self.mod=next(f for f in monic(e) if all(any(reduce(f,g))
                          for d in range(1,e//2+1) for g in monic(d)))
            V=[digits(x,e) for x in F]
            def mult(x,y):
                a=[0]*(2*e-1)
                for i,b in enumerate(x):
                    for j,c in enumerate(y): a[i+j]+=b*c
                return pack(reduce(a,self.mod))
            self.add=[[pack([a+b for a,b in zip(x,y)]) for y in V] for x in V]
            self.mul=[[mult(x,y) for y in V] for x in V]
        self.neg=[r.index(0) for r in self.add]
        self.sub=[[r[z] for z in self.neg] for r in self.add]
        self.inv=[0]+[r.index(1) for r in self.mul[1:]]
        self.sq=[self.mul[t][t] for t in F]
        self.squares=set(self.sq[1:])
        self.nu=next(i for i in F if i and i not in self.squares)
        if primitive:
            def generates(g):
                u=1
                for j in range(1,q):
                    u=self.mul[u][g]
                    if u==1: return j==q-1
                return False
            self.nu=next(i for i in range(2,q) if generates(i))
        self.Q=[[self.sub[self.sq[x]][self.mul[self.nu][self.sq[y]]] for y in F] for x in F]
        self.circles=[[] for _ in F]
        for x,y in product(F,repeat=2): self.circles[self.Q[x][y]].append((x,y))
        assert len(self.circles[0])==1 and all(len(c)==q+1 for c in self.circles[1:])

def directions(q,k):
    return (1,2,5,6) if (q,k)==(7,4) else range(k)

def constraints(K,k):
    # For each direction t, at most one neighbor at each affine base point.
    # t is a field element, encoded in range(q).
    q=K.q
    if not 0<=k<=q: raise ValueError("k outside [0,q]")
    A,M,S,I,Z=K.add,K.mul,K.sub,K.inv,K.sq
    adj=[[] for _ in range(q*q)]
    for s,t in enumerate(directions(q,k)):
        den=I[K.Q[1][t]]
        for x,y in product(range(q),repeat=2):
            h=S[x][M[K.nu][M[y][t]]]
            lam=M[den][S[Z[t]][A[h][h]]]
            if not lam: continue
            i=x*q+y
            j=A[x][lam]*q+A[y][M[t][lam]]
            assert i!=j
            adj[i].append((j,s,Z[lam]))
    assert all((i,t,d) in adj[j] for i,N in enumerate(adj) for j,t,d in N)
    return adj

def solve(K,k,seed=0,trials=40):
    q=K.q
    S,M,Z=K.sub,K.mul,K.sq
    adj=constraints(K,k)
    rand=random.Random(seed)
    four=K.add[2][2]
    @lru_cache(None)
    def choices(b,c):
        d=M[four][M[b][c]]
        return sum(1<<a for a in range(1,q)
                   if S[Z[S[S[a][b]][c]]][d] in K.squares)
    if q<=13:
        # Fail-first backtracking, with a per-trial node budget.
        def dfs(dom,depth):
            nonlocal budget
            budget-=1
            if budget<0:return None
            if depth==q*q:return labels[:]+[1]+extra
            i=min((j for j in range(q*q) if not labels[j]),
                  key=lambda j:(dom[j].bit_count(),-len(adj[j]),rank[j]))
            options=dom[i]
            while options and budget>0:
                a=(options&-options).bit_length()-1
                options&=options-1
                labels[i]=a
                nxt=dom[:]
                for j,t,d in adj[i]:
                    if labels[j]:continue
                    nxt[j]&=choices(a,M[d][extra[t]])
                    if not nxt[j]:break
                else:
                    hit=dfs(nxt,depth+1)
                    if hit:return hit
                labels[i]=0
            return None
        for trial in range(trials):
            extra=[1]*k if trial==0 else [rand.randrange(1,q) for _ in range(k)]
            labels=[0]*(q*q)
            rank=list(range(q*q))
            if trial:rand.shuffle(rank)
            budget=3000
            ans=dfs([(1<<q)-2]*(q*q),0)
            if ans:return ans
        return None
    # Heuristic order for small fields. See analytic.py for the theorem's order.
    for trial in range(trials):
        extra=[1]*k if trial==0 else [rand.randrange(1,q) for _ in range(k)]
        labels=[0]*(q*q)
        available=[(1<<q)-2]*(q*q)
        order=list(range(q*q))
        if trial: rand.shuffle(order)
        todo=set(order)
        rank={v:i for i,v in enumerate(order)}
        import heapq
        heap=[(q-1,j,i) for j,i in enumerate(order)]
        while todo:
            _,_,i=heapq.heappop(heap)
            if i not in todo: continue
            mask=available[i]
            if not mask: break
            if trial:
                for _ in range(rand.randrange(mask.bit_count())): mask&=mask-1
            a=(mask&-mask).bit_length()-1
            labels[i]=a
            todo.remove(i)
            for j,t,d in adj[i]:
                if j not in todo: continue
                available[j]&=choices(a,M[d][extra[t]])
                heapq.heappush(heap,(available[j].bit_count(),rank[j],j))
        if not todo:
            return labels+[1]+extra
    return None

def base(K,k):
    return ([(1,x,y,K.Q[x][y]) for x,y in product(range(K.q),repeat=2)]
            +[(0,0,0,1)]+[(0,1,t,K.sq[t]) for t in directions(K.q,k)])

def points(K,k,labels):
    for x,a in zip(base(K,k),labels,strict=True):
        for z in K.circles[a]: yield x+z

def verify(K,k,labels):
    """Rebuild every base secant in an extra direction via line intercepts.
    Check discriminants using (a+b-c)^2-4ab, separate from the solver."""
    q=K.q
    A,M,S,Z=K.add,K.mul,K.sub,K.sq
    assert len(labels)==q*q+1+k and all(0<a<q for a in labels)
    count=0
    for s,t in enumerate(directions(q,k)):
        buckets={}
        for x,y in product(range(q),repeat=2):
            key=S[y][M[t][x]],S[K.Q[x][y]][M[Z[t]][x]]
            buckets.setdefault(key,[]).append((x,labels[x*q+y]))
        for line in buckets.values():
            if len(line)==1: continue
            (x,a),(y,b)=line
            c=M[Z[S[x][y]]][labels[q*q+1+s]]
            D=S[Z[S[A[a][b]][c]]][M[Z[2]][M[a][b]]]
            if D not in K.squares: raise ValueError((t,x,y,a,b,c,D))
            count+=1
    assert count==k*q*(q-1)//2
    return count

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('q',type=int)
    parser.add_argument('k',type=int,nargs='?',default=4)
    parser.add_argument('--write')
    args=parser.parse_args()
    K=Field(args.q)
    labels=solve(K,args.k,trials=500)
    if not labels: raise SystemExit("No solution in these heuristic trials")
    print("p, exponent, modulus (low to high), nonsquare:",K.p,K.e,K.mod,K.nu)
    print("base triples verified:",verify(K,args.k,labels))
    print("cap size:",len(labels)*(K.q+1))
    if args.write:
        with open(args.write,'w',encoding='ascii',newline='\n') as stream:
            for pt in points(K,args.k,labels):print(*pt,file=stream)
