"""Appendix A. Check every allowed (r,A,C) for the two residual primes."""
for p,n in [(17,3),(19,2)]:
    squares={i*i%p for i in range(p)}
    if n in squares: raise ValueError('need a nonsquare')
    counts=[]
    for h in range(1,p):
        r=n*h%p
        for a in range(p):
            for c in range(p):
                if a==c and a*a%p==h: continue
                counts.append(sum(2*(m*m-h)*(m-a)%p in squares and
                                  2*r*(m*m-h)*(m-c)%p in squares
                                  for m in range(p) if m*m%p!=h))
    if min(counts)==0 or len(counts)!=(p-1)*(p*p-1):
        raise ValueError('failed to exclude a block')
    print('q, n, candidates, minimum witnesses:',p,n,len(counts),min(counts))

