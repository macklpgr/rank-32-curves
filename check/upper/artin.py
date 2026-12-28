"""Evaluate Cl[2] x Hom(Cl,F2), directly from rational points.
Unramified and valuation subspaces are verified in the companion scripts.
No factorization of any point numerator is used.
"""
import io, sys, json, math
from contextlib import redirect_stdout
from pathlib import Path
from fractions import Fraction as Q
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'certificates'))
from unramified import (check, valuation as v, residue, pivot, row, kernel, need,
                         lift, roots_small, qsquare_rows)

def bit(a,b): return (a&b).bit_count()%2
def jac(a,n):
    need(n>0 and n%2==1)
    a%=n
    j=0
    while a:
        while a%2==0:
            a//=2
            j^=n%8 in (3,5)
        j^=a%4==3 and n%4==3
        a,n=n%a,a
    need(n==1)
    return j

def split_part(n,r):
    # n = m*d. All prime factors of d divide r and (m,r)=1.
    m=n
    while (h:=math.gcd(m,r))>1:m//=h
    return m,n//m

def noncritical(X,deriv,i,n):
    x=X[i]
    def at(y):
        r=y.numerator*x.denominator-x.numerator*y.denominator
        m,d=split_part(n,r)
        return jac(r,m)^jac(int(deriv*x.denominator**2),d)
    return row(at(y) for y in X)

def binary_quad(X,B,C,r):
    # 9196 at 2, pi^2 = 2u. Work in O/(8).
    delta=(B+r)**2//4-r*r-B*r-C
    need(v(delta,2)==19)
    u=(delta//2**19)%8
    def mul(P,Q):
        a,b=P;c,d=Q
        return ((a*c+2*u*b*d)%8,(a*d+b*c)%8)
    sq={mul((a,b),(a,b)) for a in range(1,8,2) for b in range(8)}
    data=[]
    for x in X:
        t=x+Q(B+r,2)
        m=v(t,2)
        need(m<=9)
        s=pow(u,-m,8)
        data.append((s*residue(t/Q(2)**m,8)%8,(-s*2**(9-m))%8))
    def evaluate(h):
        z=(1,0)
        for i,a in enumerate(data):
            if h>>i&1:z=mul(z,a)
        need(z in sq or mul((5,0),z) in sq)
        return z not in sq
    return evaluate

def run(idx):
    with redirect_stdout(io.StringIO()):
        _,_,_,H=check(idx)
    E=json.loads(Path(f'../{idx}.json').read_text())
    a,b,c,A,G=map(int,E['ainvs'])
    points=[(Q(x),Q(y)) for x,y in E['points']]
    B,C,D=0,A,G
    if idx==9196:
        B,C,D=a*a+4*b,8*(a*c+2*A),16*(c*c+4*G)
        points=[(4*x,4*(2*y+a*x+c)) for x,y in points]
    X,Y=zip(*points)
    F=lambda x: ((x+B)*x+C)*x+D
    df=lambda x: (3*x+2*B)*x+C
    disc=B*B*C*C-4*C**3-4*B**3*D-27*D*D+18*B*C*D
    need(all(F(x)==y*y and math.isqrt(x.denominator)**2==x.denominator for x,y in points))
    val=[]
    signs={}
    # Each integer signs[p] codes unramified characters on a repeated-root prime.
    def character(z):
        return row(bit(h,z) for h in H)
    for p in map(int,E['bad_primes']):
        if p>350:continue
        j=v(disc,p)
        if p==2 and idx==9196:
            r=lift(F,df,p,1,1,60)
            ev=binary_quad(X,B,C,r)
            signs[p]=row(ev(h) for h in H)
        elif p in (2,3) and idx==9197:
            R=roots_small(F,df,p,9)
            chars=[]
            for r in R:
                z=qsquare_rows(X,p,r)
                val.append(z[0])
                need(all(character(t)==0 for t in z[:-1]))
                chars.append(character(z[-1]))
            if p==2:
                need(chars[0]==0 and R[0]%2==0 and chars[1]==chars[2])
                signs[p]=chars[1]
            else:
                need(not any(chars))
                signs[p]=0
        elif (idx,p) in [(9196,5),(9197,7),(9197,17)]:
            signs[p]=0
        else:
            r0,=[a for a in range(p) if F(a)%p==0 and df(a)%p]
            r=lift(F,df,p,r0,1)
            need(character(qsquare_rows(X,p,r)[1])==0)
            t=-Q(B+r,2)
            if j%2:
                u=disc//p**j
                def unitbit(x):
                    m=v(x-t,p)
                    need(2*m<j)
                    return jac(residue((x-t)/Q(p)**m,p)*pow(u,-m,p),p)
                signs[p]=character(row(unitbit(x) for x in X))
            else:
                val.append(row(v(math.gcd(y.numerator,df(x).numerator),p)%2 for x,y in points))
                if jac(disc//p**j,p):
                    signs[p]=0
                else:
                    h=j//2
                    q=((B+r)**2-4*(r*r+B*r+C))//p**j
                    a=next(a for a in range(1,p) if (a*a-q)%p==0)
                    z=(-B-r+p**h*a)*pow(2,-1,p**(h+1))%p**(h+1)
                    z=lift(F,df,p,z,h+1)
                    signs[p]=character(qsquare_rows(X,p,z)[1])
                    need(signs[p]==character(qsquare_rows(X,p,(-B-r-z)%p**24)[1]))
    Z=list(kernel(val,32))
    need(len(Z)-len(H)==(1 if idx==9196 else 2))
    need(all(not bit(h,z) for h in H for z in val))
    cols=[]
    for i,(x,y) in enumerate(points):
        n=abs(y.numerator)
        a=0
        for p,s in signs.items():
            if n%p==0:
                if df(x).numerator%p==0 and v(n,p)%2:a^=s
                n//=p**v(n,p)
        need(n%2 and math.gcd(n,df(x).numerator)==1)
        a^=character(noncritical(X,df(x),i,n))
        cols.append(a)
    def pair(mask):
        z=0
        for i,c in enumerate(cols):
            if mask>>i&1:z^=c
        return z
    R=[pair(z) for z in Z]
    rank=len(pivot(R))
    print(idx,'characters',len(H),'virtual units',len(Z),'rank',rank,'4-rank if g sharp',len(H)-rank)
    print('virtual-unit masks',' '.join(f'{z:08x}' for z in Z))
    print('Artin columns',' '.join(f'{z:06x}' for z in R))
    print('on unramified masks',' '.join(f'{pair(h):06x}' for h in H))
    print('quadratic characters vanishing on Cl[2] if sharp',' '.join(f'{z:06x}' for z in kernel(R,len(H))))

    return X,df,H,signs,list(kernel(R,len(H)))
if __name__=='__main__':
    for idx in (9196,9197):run(idx)
