"""Independent distinct-slope obstruction check for small odd fields.
Requires NumPy and independent.py in the same directory. Run python obstruction.py.

This verifier works directly with the coordinate equations, not the character
criterion in the manuscript. For r_1,r_2,r distinct the only possible weights
are proportional to (r_2-r, r-r_1, r_1-r_2). Choose b_2=e_2=0. For any
b_1 and e_1 solve for b_3 and e_3 by linearity. The two quadratic equations
then give labels A,C of a forbidden extra block, independently of each other.
For these witnesses the full collinear triples exist by construction.
"""
from itertools import combinations
from independent import char,field,require
from functools import lru_cache

def count(q):
    A,M,S,I,n,N = field(q)
    # Convert tables to Python ints for fast bitmasks.
    A,M,S,I = [t.tolist() for t in (A,M,S,I)]
    r_u = [M[n][M[u][u]] for u in range(q)]
    @lru_cache(None)
    def scaled_squares(k):
        return {M[k][M[x][x]] for x in range(q)}
    @lru_cache(None)
    def image(d,k):
        out=0
        for sq in scaled_squares(k): out |= 1<<A[d][sq]
        return out
    pairs=[(u,v,r_u[u],r_u[v]) for u,v in combinations(range(1,q),2)
           if r_u[u]!=r_u[v]]
    witnesses=survive=0
    for r in range(1,q):
        # Row A encodes all possible C by a bit mask.
        pending=[(1<<q)-1]*q
        for u in range(1,q):
            if r_u[u]==r: pending[u] &= ~(1<<u)
        for u,v,r1,r2 in pairs:
            if r in (r1,r2):continue
            # i = -lambda1/lambda3, j = -lambda2/lambda3.
            i=M[S[r][r2]][I[S[r1][r2]]]
            j=S[1][i]
            require(A[M[i][r1]][M[j][r2]]==r and i and j,'bad weights')
            # b3=i*b1, e3=i*e1. The constant part in both rows is i*u+j*v.
            d=A[M[i][u]][M[j][v]]
            f=M[I[2]][S[i][M[i][i]]]
            g=M[I[2]][S[M[i][I[r1]]][M[M[i][i]][I[r]]]]
            forbidden_x=image(d,f)
            forbidden_y=image(d,g)
            require(f and g,'degenerate')
            while forbidden_x:
                b=forbidden_x&-forbidden_x
                pending[b.bit_length()-1] &= ~forbidden_y
                forbidden_x ^= b
            witnesses+=1
            if not any(pending): break
        survive+=sum(mask.bit_count() for mask in pending)
    return q,n,(q-1)*(q*q-1),survive,witnesses

if __name__=='__main__':
    print('q,n,candidates,surviving,block_pair_tests')
    for q in range(7,79,2):
        if char(q):
            row=count(q)
            require(q<17 or row[3]==0, q,'extra block survived')
            print(*row,sep=',',flush=True)
