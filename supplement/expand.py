"""Expand an archived certificate, optionally saving the coordinates."""
import argparse
from pathlib import Path
from lift import Field, points, verify

def expand(q):
    K=Field(q)
    raw=(Path(__file__).parent/'certificates'/f'q{q}.bin').read_bytes()
    w=1 if q<256 else 2
    if len(raw)!=w*(q*q+5): raise ValueError('Unexpected certificate length')
    labels=[int.from_bytes(raw[i:i+w],'little') for i in range(0,len(raw),w)]
    verify(K,4,labels)
    return K,points(K,4,labels)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q',type=int)
    parser.add_argument('--write')
    parser.add_argument('--direct',action='store_true')
    args=parser.parse_args()
    if not __debug__: raise SystemExit('Run with assertions enabled')
    if args.direct and args.q>19: raise SystemExit('Quadratic test restricted to q <= 19')
    K,rows=expand(args.q)
    if args.direct:
        from direct import check
        rows=list(rows)
        check(K,rows)
    if args.write:
        with open(args.write,'w',encoding='ascii',newline='\n') as stream:
            for pt in rows: print(*pt,file=stream)
    print('q, nu, modulus, size:', K.q,K.nu,K.mod,(K.q+1)*(K.q*K.q+5))

