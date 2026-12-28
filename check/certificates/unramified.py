"""Exact local linear algebra for two ICARM cubic fields. See notes.md."""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt, gcd
import json
import argparse
import subprocess

def need(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")

def valuation(x, p):
    if x == 0: return 10**6
    a,b = x.numerator, x.denominator
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v

def residue(x, m):
    return (x.numerator * pow(x.denominator, -1, m)) % m

def row(bits):
    return sum((int(bit) << i) for i,bit in enumerate(bits))

def pivot(rows):
    basis = {}
    for r in rows:
        while r:
            j=r.bit_length()-1
            if j not in basis:
                basis[j]=r
                break
            r ^= basis[j]
    return basis

def kernel(rows, n):
    basis = pivot(rows)
    for j in range(n):
        if j not in basis:
            v=1<<j
            for k in sorted(basis):
                v |= (((basis[k]&v).bit_count()&1)<<k)
            need(all((r&v).bit_count()%2==0 for r in rows))
            yield v

def oddprime(p):
    return p % 2 == 1 and p > 2 and all(p%i for i in range(3,isqrt(p)+1,2))

def lift(F, dF, p, r, k, target=24):
    """r mod p^k with v(F'(r))=t<k and v(F(r))>=k+t defines one root in that disk."""
    t=valuation(dF(r),p)
    need(t < k and valuation(F(r),p) >= k+t)
    while k < target:
        r += (- (F(r)//p**(t+k)) * pow(dF(r)//p**t,-1,p) % p)*p**k
        k += 1
    need(valuation(F(r),p)>=k+t)
    return r

def roots_small(F,dF,p,k):
    candidates=[0]
    for j in range(k):
        candidates=[x+h*p**j for x in candidates for h in range(p) if F(x+h*p**j)%p**(j+1)==0]
    roots=sorted(set(lift(F,dF,p,x%p**(k-valuation(dF(x),p)),k-valuation(dF(x),p))
                     for x in candidates if 2*valuation(dF(x),p)<k))
    need(len(roots)==3)
    return roots

def qsquare_rows(X,p,r):
    z=[x-r for x in X]
    val=[valuation(t,p) for t in z]
    need(max(val)+(3 if p==2 else 1)<=24)
    u=[residue(t/Q(p)**v,8 if p==2 else p) for t,v in zip(z,val)]
    vals=row(v&1 for v in val)
    if p==2:
        return [vals,row((x>>1)&1 for x in u),row(x in (3,5) for x in u)]
    return [vals,row(pow(x,(p-1)//2,p)==p-1 for x in u)]

def dyadic_pair_rows(X,B,C,r):
    # beta = (X+(B+r)/2) - 2^9 pi, pi^2 = 2u.
    delta=(B+r)**2//4-r*r-B*r-C
    need((B+r)%2==0 and valuation(delta,2)==19)
    u=(delta>>19)%8
    def mul(x,y,m):
        a,b=x;c,d=y
        return ((a*c+2*u*b*d)%m, (a*d+b*c)%m)
    v=[x+Q(B+r,2) for x in X]
    need(max(valuation(t,2) for t in v)<=9)
    units=[(residue(t/Q(2)**valuation(t,2),8), (-2**(9-valuation(t,2)))%8) for t in v]
    # Normalize by pi^(2v), retaining the unit factor u^(-v).
    units=[(a*pow(u,-valuation(t,2),8)%8,b*pow(u,-valuation(t,2),8)%8) for (a,b),t in zip(units,v)]
    def classes(m):
        unitset={(i,j) for i in range(1,m,2) for j in range(m)}
        sq={mul(w,w,m) for w in unitset}
        labels={w:0 for w in sq}
        while len(labels)<len(unitset):
            a=min(unitset-labels.keys())
            bit=len(labels)//len(sq)
            labels.update({mul(a,w,m):b|bit for w,b in list(labels.items())})
        need(len(labels)==len(unitset))
        return [row((labels[(x%m,y%m)]>>k)&1 for x,y in units)
                for k in range((len(labels)//len(sq)).bit_length()-1)]
    return classes(4), classes(8)

INDEX = {
    9196: ([26750733124499192636491248393935997491221719215971,
            -502246858039796895762036953416154180739030,
            7466817272668092631503850056967145, 16055033006053795146032640],
           16055033006053795146032640,2488939090889364210501283352322380),
    9197: ([-12448737518982265192517889701102445462768,
            -3825132905303015669115198433961779463,
            -124165683561980914201027409619267, 170457860488075295834835500],
           -511373581464225887504506500,124165683561980914201027409619267)
}

def projective(poly,p):
    return [i for i in range(p) if sum(a*i**j for j,a in enumerate(poly))%p==0]+([p] if poly[3]%p==0 else [])

def label(index,p,x):
    poly,A,H=INDEX[index]
    need(valuation(A,p)<24)
    z=Q(x-H,A)
    t=p if valuation(z,p)<0 else residue(z,p)
    need(t in projective(poly,p))
    return t

def splitlabels(index,p,roots,v):
    # For split K_p, find which unramified bits vanish on the unramified local kernel.
    ram=[w for z in v for w in z[:-1]]
    rank=len(pivot(ram))
    labels=[label(index,p,x) for x in roots]
    need(len(set(labels))==3)
    cut=[t for t,z in zip(labels,v) if len(pivot(ram+[z[-1]]))==rank]
    print("  forced to split:",[(p,t) for t in cut])
    need(len(cut)==(3 if index==9197 and p==3 else 1))
    return cut

def verify_tails(gp):
    certs = [json.loads(line) for line in Path(__file__).with_name("primecerts.txt").read_text().splitlines()]
    primes = {cert if isinstance(cert,int) else cert[0][0] for cert in certs}
    need(all(isinstance(p,int) and p>349 for p in primes))
    # Verify every certificate, including the small primes stored as single integers.
    commands = "".join(f'print(primecertisvalid({json.dumps(c)}))\n' for c in certs)
    job = subprocess.run([gp, "-fq", "-s", "64000000"], input=commands, capture_output=True, text=True, check=True)
    need(job.stdout.split() == ["1"]*len(certs) and not job.stderr)
    print("PARI verified the",len(certs),"tail primes")
    return primes

def signs(gp, model, primes):
    cmd=f'E=ellinit({model});P={primes};print(apply(p->ellrootno(E,p),P))\n'
    s=subprocess.run([gp,"-fq","-s","64000000"],input=cmd,capture_output=True,text=True,check=True)
    z=json.loads(s.stdout)
    need(not s.stderr and len(z)==len(primes) and all(t in (-1,1) for t in z))
    need(z.count(-1)%2==1)
    print("PARI finite root numbers",z,"global +1")

def check(index, certified=None, gp=None):
    data=json.loads((Path(__file__).resolve().parent.parent / f"{index}.json").read_text())
    a,b,c,d,e=map(int,data['ainvs'])
    xy=[(Q(x),Q(y)) for x,y in data['points']]
    need(len(xy)==32)
    for x,y in xy:
        need(y*y+a*x*y+c*y==x**3+b*x*x+d*x+e)
    if index==9196:
        B,C,D=a*a+4*b, 8*(a*c+2*d),16*(c*c+4*e)
        pts=[(4*x,4*(2*y+a*x+c)) for x,y in xy]
    else:
        need((a,b,c)==(0,0,0))
        B,C,D=0,d,e
        pts=xy
    F=lambda x: ((x+B)*x+C)*x+D
    dF=lambda x: (3*x+2*B)*x+C
    disc=B**2*C**2-4*C**3-4*B**3*D-27*D**2+18*B*C*D
    need(disc!=0 and all(y**2==F(x) and y for x,y in pts))
    poly,A,H=INDEX[index]
    need(all(F(A*t+H)*poly[3]==A**3*sum(a*t**j for j,a in enumerate(poly)) for t in range(4)))
    tail=abs(disc)
    for p in range(2,350):
        while tail%p==0:
            tail//=p
    if certified is not None:
        factors=[p for p in certified if tail%p==0]
        for p in factors:
            tail//=p
        need(tail==1)
        print(index, "squarefree tail certified,",len(factors),"primes")
        primes=[2]+[p for p in range(3,350,2) if oddprime(p) and disc%p==0]+sorted(factors)
        if gp: signs(gp,[a,b,c,d,e],primes)
    X=[x for x,y in pts]
    no_root=61 if index==9196 else 31
    need(oddprime(no_root) and all(F(r)%no_root for r in range(no_root)))
    # A ramified odd place needs a common zero of F and F' at an integral x.
    exceptions=set()
    for x in X:
        h=gcd(F(x).numerator,dF(x).numerator)
        for p in range(2,350):
            if h%p==0:
                exceptions.add(p)
                while h%p==0: h//=p
        need(h==1)
    print(f"\n{index}: nonsingular, irreducible mod {no_root}, {len(X)} points")
    print("exceptional divisors from gcd:",sorted(exceptions))
    ram=[]
    full=[]
    odd_valuations=[]
    def add(p,a,b,bound):
        if a:
            need(len(pivot(a+b))==bound)
        ram.extend(a)
        full.extend((p,i,v) for i,v in enumerate(b) if v)
        print("place",str(p).rjust(4),"ram rank",len(pivot(a)),"full detected",len(pivot(a+b)),"local dim",bound)
        need(len(pivot(a+b))<=bound)
    if index==9197:
        need(disc>0 and B==0 and C<0 and D>0)
        add('real',[row(x<0 or dF(x)<0 for x in X)],[],1)
        for p in (2,3):
            roots=roots_small(F,dF,p,9)
            v=[qsquare_rows(X,p,r) for r in roots]
            forced=splitlabels(index,p,roots,v)
            odd_valuations.extend(z[0] for z in v)
            if p==2:
                need(forced==[2])
                need(len(pivot([z[0] for z in v]))==1)
                need(all(z[0]==0 for x,z in zip(roots,v) if label(index,p,x) in forced))
            add(p,[w for z in v for w in z[:-1]],[z[-1] for z in v],3 if p==2 else 2)
    else:
        need(disc<0)
        r=lift(F,dF,2,1,1,60)
        a,b=dyadic_pair_rows(X,B,C,r)
        v=qsquare_rows(X,2,r)
        need(v[0]==0)  # simple component, quadratic component normalized by pi^(2m)
        need((((B+r)**2//4-r*r-B*r-C)>>19)&7==7)
        for ix,corr,unit in [(0,Q(4),5),(3,Q(1,16),7)]:
            need(residue(corr*(X[ix]-r),8)==1 if ix==0 else residue(X[ix]-r,8)==1)
            need(residue(corr*(X[ix]+Q(B+r,2)),8)==unit)
            need(residue(corr*512,8)==0)
        add(2,a+v[:2],b+v[2:],2)
    for p in range(3,350,2):
        if not oddprime(p) or disc%p or (index==9197 and p==3):
            continue
        roots=[x for x in range(p) if F(x)%p==0 and dF(x)%p]
        if not roots:
            k=2
            while k<6 and any(F(x)%p**k==0 for x in range(p**k)):
                k+=1
            need(k<6)
            print("place",str(p).rjust(4),"no roots modulo",p**k,"local dim 0")
            continue
        need(len(roots)==1)
        r=lift(F,dF,p,roots[0],1)
        j=valuation(disc,p)
        h=j//2
        split=(j%2==0 and pow(disc//(p**j),(p-1)//2,p)==1)
        extra=qsquare_rows(X,p,r)
        need(not extra[0])
        a=[]
        if not j%2:
            a=[row(min(valuation(2*x+B+r,p),h)&1 for x in X)]
        if split:
            L=(B+r)**2-4*(r*r+B*r+C)
            U=L//(p**(2*h))
            w=next(i for i in range(1,p) if (i*i-U)%p==0)
            w=lift(lambda z:z*z-U,lambda z:2*z,p,w,1)
            t=((-B-r+p**h*w)*pow(2,-1,p**(h+1)))%p**(h+1)
            t=lift(F,dF,p,t,h+1)
            u=qsquare_rows(X,p,t)
            need(u[0]==a[0])
            t2=(-B-r-t)%p**24
            forced=splitlabels(index,p,[r,t,t2],[extra,u,qsquare_rows(X,p,t2)])
            need(forced==[label(index,p,r)]==[p])
            extra+=u
        elif not j%2:
            need(projective(poly,p)==[label(index,p,r)]==[p])
            print("  forced to split:",[(p,label(index,p,r))])
        odd_valuations.extend(a)
        add(p,a,extra,2 if split else 1)
    print("valuation rank",len(pivot(odd_valuations)))
    need(len(pivot(odd_valuations))==(7 if index==9196 else 12))
    base=list(kernel(ram,32))
    need(len(base)==(24 if index==9196 else 18))
    print("ramification rank",len(pivot(ram)),"everywhere unramified",len(base))
    print("kernel masks", ' '.join(f'{v:08x}' for v in base))
    print("full including small bad places",len(pivot(ram+[v for _,_,v in full])))
    allchars=[]
    for p in range(3,2000,2):
        if not oddprime(p) or disc%p==0 or any(x.denominator%p==0 for x in X): continue
        for r in range(p):
            if F(r)%p:continue
            z=[residue(x-r,p) for x in X]
            if 0 in z: continue
            bit=row(pow(t,(p-1)//2,p)==p-1 for t in z)
            if len(pivot([v for _,_,v in allchars]+[bit]))>len(allchars):
                allchars.append((p,r,bit))
        if len(allchars)==32:break
    need(len(allchars)==32)
    diag=list(ram)
    selection=[]
    for p,r,v in allchars:
        if len(pivot(diag+[v]))>len(pivot(diag)):
            diag.append(v)
            selection.append((p,r))
    need(len(selection)==len(base))
    print("independent on full kernel via",selection)
    return ram,full,allchars,base

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument("--gp", help="path to PARI/GP to also verify discriminant tail primality")
    args=parser.parse_args()
    certified=verify_tails(args.gp) if args.gp else None
    if certified is None:
        print("Point and unramified lower bounds only. Use --gp gp to include prime certificates for the universal local bounds.")
    for i in (9196,9197):
        check(i,certified,args.gp)
