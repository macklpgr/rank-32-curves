"""Check cubic relations independently, with no rankbound imports."""
import gzip, json, math, sys, subprocess, itertools
from array import array
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec=50
def need(b):
    if not b: raise ValueError("certificate failure")

def field(i,w,gp):
    d=json.loads(Path(f'../{i}.json').read_text())
    need(w['curve']['ainvs']==d['ainvs'] and w['rank_lower_bound']['points']==d['points'])
    a,b,c,d4,d6=map(int,d['ainvs'])
    B,C,H=a*a+4*b,8*(a*c+2*d4),16*(c*c+4*d6)
    poly=list(map(int,w['field']['poly']))
    need(len(poly)==4 and math.gcd(*poly)==1)
    h,k={9196:(2488939090889364210501283352322380,16055033006053795146032640),
         9197:(496662734247923656804109638477068,-2045494325856903550018026000)}[i]
    for t in range(4):
        X=h+k*t
        need((X**3+B*X**2+C*X+H)*poly[3]==k**3*sum(v*t**j for j,v in enumerate(poly)))
    e,f,g,u=poly
    disc=g*g*f*f-4*u*f**3-4*g**3*e-27*u*u*e*e+18*u*g*f*e
    need(disc!=0)
    P=sorted(set(map(int,d['bad_primes']))|{2})
    cmd=f"""P=x^3+({B})*x^2+({C})*x+({H});
L={P};
print(polisirreducible(P))
print(prod(i=1,#L,isprime(L[i])))
D=abs(poldisc(P));for(i=1,#L,D=D/L[i]^valuation(D,L[i]));print(D)
print(nfdisc([P,L]))
"""
    r=subprocess.run([gp,'-fq','-s','128000000'],input=cmd,capture_output=True,text=True,check=True,timeout=60)
    need(not r.stderr and r.stdout.split()==['1','1','1',str(disc)])
    print(i,'maximal cubic form of discriminant',disc,flush=True)
    return poly,disc

def table(B):
    t=bytearray([1])*B
    t[:2]=b'\0\0'
    for p in range(2,math.isqrt(B-1)+1):
        if t[p]: t[p*p::p]=bytes((B-1-p*p)//p+1)
    return t

def roots(poly,primes,gp):
    e,f,g,u=poly
    job=f"F={u}*x^3+({g})*x^2+({f})*x+({e});\n"
    def chunk(P):
        return f'v={P};for(i=1,#v,p=v[i];A=Mod(1,p)*F;R=lift(polrootsmod(A,p));print(p," ",R))\n'
    job+=''.join(chunk(primes[k:k+400]) for k in range(0,len(primes),400))
    z=subprocess.run([gp,'-fq'],input=job,capture_output=True,check=True,text=True)
    need(not z.stderr and len(z.stdout.splitlines())==len(primes))
    out={}
    for p,line in zip(primes,z.stdout.splitlines()):
        q,s=line.split(' ',1)
        need(int(q)==p)
        R=json.loads(s.rstrip('~'))
        r=[]
        for x in R:
            need(0<=x<p and ((u*x+g)*x*x+f*x+e)%p==0)
            r.append(x)
            if (3*u*x*x+2*g*x+f)%p==0:
                r.append(x)
                if (3*u*x+g)%p==0:r.append(x)
        for c in reversed(poly):
            if c%p:break
            r.append(p)
        need(len(r) in (0,1,3))
        out[p]=r
    return out

def build(w,poly,pr,gp,T):
    rel=w['relations']
    free={int(x[2:]) for x in rel if x.startswith('f:')}
    need(all(2<=p<len(pr) and pr[p] for p in free))
    types=roots(poly,sorted(set(p for p in range(T) if pr[p]) | free),gp)
    labels={}
    def col(p,r):
        return labels.setdefault((p,r),len(labels))
    for p in types:
        if p<T:
            for r in types[p]:col(p,r)
    small=len(labels)
    print('degree-one primes below',T,small,flush=True)
    e,f,g,u=poly
    adj=[]
    s=abs(u)
    for p in range(2,T):
        if s==1:break
        if s%p==0 and pr[p]:
            while s%p==0:
                adj.append(col(p,p))
                s//=p
    need(s==1)
    print('checking',len(rel),'relations',flush=True)
    raw=array('I')
    for x in rel:
        if x.startswith('f:'):
            p=int(x[2:])
            need(len(types[p])==3)
            row=[col(p,r) for r in types[p]]
        else:
            ab,t=x.split(':')
            a,b=map(int,ab.split(','))
            need(math.gcd(a,b)==1)
            norm=abs(((u*a+g*b)*a+f*b*b)*a+e*b**3)
            P=[int(h,16) for h in t.split(',') if h]
            need(math.prod(P)==norm)
            row=adj.copy()
            for p in P:
                need(2<=p<len(pr) and pr[p])
                r=p if b%p==0 else a*pow(b,-1,p)%p
                row.append(col(p,r))
        raw.append(len(row))
        raw.extend(row)
    ops=w['ops']
    piv=list(itertools.accumulate(w['pivots']))
    need(len(ops)%2==0 and all(0<=t<len(rel) for t in ops+piv))
    print('labels',len(labels),'ops',len(ops)//2,'selected',len(piv),flush=True)
    with open(f'temp{idx}.bin','wb') as dst:
        array('I',[len(rel),len(labels),small,len(ops)//2,len(piv)]).tofile(dst)
        raw.tofile(dst)
        array('I',ops).tofile(dst)
        array('I',piv).tofile(dst)
    return types,labels

if __name__=='__main__':
    idx=int(sys.argv[1])
    gp=sys.argv[2] if len(sys.argv)>2 else './gp-bin/gp'
    W=Path(f'icarm{idx}.witness.json.gz')
    if not W.exists(): W=Path('../descent')/W
    with gzip.open(W) as src:w=json.load(src)
    poly,disc=field(idx,w,gp)
    T={9196:267056,9197:189328}[idx]
    types,labels=build(w,poly,table(1<<23),gp,T)
    from weights import prime_sum,S
    T1={9196:130000,9197:100000}[idx]
    skip=lambda p: p>500 and p%101==1 and disc%p!=0
    A,B,num,miss,cost,_=prime_sum(types,T1,disc,skip)
    need(A>B)
    print('support',T1,'retained labels',num,'omitted labels',miss,
          'prime sum >',A//S,'log|D| <',1+B//S,flush=True)
    path=Path(f'temp{idx}.bin')
    try:
        with path.open('rb') as src:
            ans=subprocess.run(['./rank'],stdin=src,capture_output=True,text=True,check=True)
        print(ans.stderr.strip())
        rank,aux,g=map(int,ans.stdout.splitlines()[0].split())
        free=list(map(int,ans.stdout.splitlines()[1].split()))
        small=sum(len(set(R)) for p,R in types.items() if p<T)
        need(g==small-rank+aux==len(free))
        print('rank',rank,'large-column rank',aux,'upper bound on cubic 2-rank',g)
        need(g<={9196:24,9197:18}[idx])
    finally:
        path.unlink(missing_ok=True)
