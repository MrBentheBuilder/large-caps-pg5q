"""Guaranteed construction for a pair (q,k) satisfying the analytic inequality.
Uses quadratic-size arithmetic tables. Try python analytic.py 263 4.
"""
from lift import Field, constraints, verify, points
import argparse

def construct(q,k):
    if not 3<=k<=q: raise ValueError('Need 3 <= k <= q')
    m=k-1
    a=q-m-(m+1)*2**m
    b=(m-1)*(2**m-1)
    if a<=0 or a*a<=q*b*b:
        raise ValueError('Outside the sufficient analytic bound')
    K=Field(q,primitive=True)
    adj=constraints(K,k)
    order=[0]
    seen={0}
    for i in order:
        for j,t,h in adj[i]:
            if j not in seen:
                order.append(j)
                seen.add(j)
    if len(order)!=q*q: raise ArithmeticError('Disconnected graph')
    S,M,Z=K.sub,K.mul,K.sq
    labels=[0]*(q*q)+[1]*(1+k)
    for i in reversed(order):
        tests=[(K.add[labels[j]][h], M[Z[2]][M[labels[j]][h]])
               for j,t,h in adj[i] if labels[j]]
        if len(tests)>m: raise ArithmeticError('Bad order')
        labels[i]=next(x for x in range(1,q)
                       if all(S[Z[S[x][s]]][d] in K.squares for s,d in tests))
    return K, labels

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('q',type=int)
    parser.add_argument('k',type=int)
    parser.add_argument('--write')
    args=parser.parse_args()
    K,labels=construct(args.q,args.k)
    print('q, k, nu, modulus:', K.q,args.k,K.nu,K.mod)
    print('verified base triples:',verify(K,args.k,labels))
    print('cap size:',len(labels)*(K.q+1))
    if args.write:
        with open(args.write,'w',encoding='ascii',newline='\n') as stream:
            for pt in points(K,args.k,labels): print(*pt,file=stream)

