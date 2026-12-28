"""Verify power relations and evaluate an unramified character."""
from artin import run,need,bit,jac
import io,json,gzip,math
from contextlib import redirect_stdout
from pathlib import Path
def getchi(i):
    with redirect_stdout(io.StringIO()):
        X,df,H,signs,ker=run(i)
    h,=ker
    mask=0
    for j,z in enumerate(H):
        if h>>j&1:mask^=z
    coords=[(x.numerator,x.denominator) for j,x in enumerate(X) if mask>>j&1]
    from unramified import INDEX
    poly,k,h0=INDEX[i]
    def chi(p,r):
        if p in signs:
            # For a bad prime the simple factor is the infinity label
            # except when the character is already zero on all factors.
            if not bit(signs[p],h) or r==p:return 0
            return 1
        need(r<p and k%p)
        a=(k*r+h0)%p
        total=1
        for num,den in coords:
            z=(num-den*a)%p
            total=total*(z or df(a))%p
        return jac(total,p)
    return chi

def verify(i,gp):
    from audit import field,table,roots
    from unramified import INDEX,pivot
    from collections import Counter
    W=Path(f'icarm{i}.witness.json.gz')
    if not W.exists(): W=Path('../descent')/W
    with gzip.open(W) as fp:w=json.load(fp)
    poly,_=field(i,w,gp)
    need(poly==INDEX[i][0])
    with gzip.open(f'full-{i}.txt.gz','rt') as f:
        tests=json.loads(next(f))
        co=bytes.fromhex(next(f))
        need(len(co)==2*len(w['relations']))
        rows=[]
        for j,x in enumerate(w['relations']):
            c=co[2*j]+256*co[2*j+1]
            if c:rows.append((c,x))
        for line in f:
            c,x=line.strip().split(' ')
            rows.append((int(c),x))
    del w
    degrees={9196:[4,4],9197:[8,8,8]}[i]
    need(len(tests)==len(degrees))
    prime=table((1<<23)+10000)
    free=sorted({int(x[2:]) for _,x in rows if x.startswith('f:')})
    need(all(2<=p<1<<23 and prime[p] for p in free))
    R=roots(poly,free,gp)
    a0,a1,a2,a3=poly
    for p,r in tests:
        need((1<<23)<p<len(prime) and prime[p] and p%4==1 and a3%p)
        need(0<=r<p and (((a3*r+a2)*r+a1)*r+a0)%p==0)
    J=[]
    u=abs(a3)
    for p in range(2,1000):
        while u%p==0:
            J.append((p,p))
            u//=p
    need(u==1)
    vals=[Counter() for d in degrees]
    signs=[0]*len(tests)
    for code,x in rows:
        coeff=[(code>>(4*j))&15 for j in range(len(degrees))]
        need(0<code<16**len(coeff) and all(v<d for v,d in zip(coeff,degrees)))
        pos=[]
        if x.startswith('f:'):
            p=int(x[2:])
            need(len(R[p])==3)
            pos=[(p,r) for r in R[p]]
            neg=[]
            a,b=p,0
        else:
            ab,ps=x.split(':')
            a,b=map(int,ab.split(','))
            need(math.gcd(a,b)==1)
            P=[int(q,16) for q in ps.split(',') if q]
            need(math.prod(P)==abs(((a3*a+a2*b)*a+a1*b*b)*a+a0*b**3))
            for p in P:
                need(2<=p<1<<23 and prime[p])
                r=p if b%p==0 else a*pow(b,-1,p)%p
                pos.append((p,r))
            neg=J
        for v,c in zip(vals,coeff):
            if c:
                for l in pos:v[l]+=c
                for l in neg:v[l]-=c
        bits=sum((c%2)<<j for j,c in enumerate(coeff))
        for t,(p,r) in enumerate(tests):
            if bits and jac(a-r*b,p):signs[t]^=bits
    print(i,len(rows),'principal ideals checked')
    chi=getchi(i)
    saved={}
    for j,(v,d) in enumerate(zip(vals,degrees)):
        need(all(e%d==0 for e in v.values()))
        active=[l for l,e in v.items() if (e//d)%2]
        for l in active:
            if l not in saved:saved[l]=chi(*l)
        z=sum(saved[l] for l in active)%2
        print('power',d,'odd exponents after division',len(active),'character',(-1)**z)
        need(z==1)
    if tests:
        print('signatures',signs)
        need(len(pivot(signs))==len(degrees))
    print('cyclic factor of exact order',degrees[0],'given the stated 2-rank')
if __name__=='__main__':
    import sys
    verify(int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else './gp-bin/gp')
