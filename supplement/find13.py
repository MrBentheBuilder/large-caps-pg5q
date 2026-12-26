"""Reproduce the q=13 five-direction labels by backtracking with arc consistency."""
from independent import edges,field,norm_image
from collections import deque
from pathlib import Path



def problem(q,T):
    A,M,S,I,nu,N=field(q)
    W=norm_image(q)
    M,I=M.tolist(),I.tolist()
    tables=[None]
    for d in range(1,q):
        lut=[0]*(1<<q)
        for a in range(1,q):
            lut[1<<a]=sum(1<<b for b in range(1,q)
                if not W[M[I[a]][b],M[I[a]][d]])
        for m in range(2,1<<q,2):
            if m&(m-1):
                lut[m]=lut[m&(m-1)]|lut[m&-m]
        tables.append(lut)
    adj=[[] for _ in range(q*q)]
    for t in T:
        for i,j,l in zip(*edges(q,t)):
            i,j,l=int(i),int(j),int(l)
            adj[i].append((j,t,M[l][l]))
            adj[j].append((i,t,M[l][l]))
    def solve(extra):
        graph=[[(j,tables[M[d][extra[t]]]) for j,t,d in neigh] for neigh in adj]
        def dfs(dom):
            k=min((v.bit_count(),-len(graph[i]),i) for i,v in enumerate(dom) if v&(v-1))
            i=k[2]
            opts=dom[i]
            while opts:
                vals=dom.copy()
                vals[i]=opts&-opts
                opts &= opts-1
                queue=deque([i])
                while queue:
                    x=queue.popleft()
                    for y,lut in graph[x]:
                        v=lut[vals[x]] & vals[y]
                        if not v:break
                        if v!=vals[y]:
                            vals[y]=v
                            queue.append(y)
                    else:continue
                    break
                else:
                    if all((v&(v-1))==0 for v in vals):
                        return [v.bit_length()-1 for v in vals]
                    ans=dfs(vals)
                    if ans:return ans
            return None
        return dfs([(1<<q)-2]*(q*q))
    return solve({t:1 for t in T})+[1]*(len(T)+1)

if __name__=='__main__':
    data=bytes(problem(13,range(5)))
    if data != (Path(__file__).parent/'five13.bin').read_bytes():
        raise ValueError('different result')
    print('Reproduced all',len(data),'labels')

