from pathlib import Path
from lift import Field,solve,verify
out=Path(__file__).parent/'certificates'
out.mkdir(exist_ok=True)
for q in range(7,263,2):
    try: K=Field(q)
    except ValueError: continue
    k=4
    a=solve(K,k, trials=500)
    if not a: raise RuntimeError(q)
    count=verify(K,k,a)
    (out/f'q{q}.bin').write_bytes(b''.join(n.to_bytes(1 if q<256 else 2,'little') for n in a))
    print(q,k,count,(q*q+1+k)*(q+1))
