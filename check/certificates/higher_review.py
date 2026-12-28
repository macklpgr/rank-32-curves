"""Independent local and unit-signature spot checks for upper/powers.py."""
import sys
sys.dont_write_bytecode=True
import io,gzip,json,subprocess
from contextlib import redirect_stdout
from fractions import Fraction as Q
from pathlib import Path
from unramified import INDEX,need,check,oddprime,pivot,valuation
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'upper'))

def qdata(index):
    out=(ROOT/'upper'/'artin-results.txt').read_text().splitlines()
    i=next(i for i,a in enumerate(out) if a.startswith(str(index)+' '))
    cols=[int(a,16) for a in out[i+2].split()[2:]]
    char=int(out[i+4].split()[-1],16)
    with redirect_stdout(io.StringIO()):
        _,_,_,H=check(index)
    need(0<char<1<<len(H))
    need(len(pivot(cols))==len(H)-1)
    need(all((char&c).bit_count()%2==0 for c in cols))
    mask=0
    for j,z in enumerate(H):
        if char>>j&1:mask ^= z
    return mask

def local(index,gp):
    mask=qdata(index)
    E=json.loads((ROOT/f'{index}.json').read_text())
    a,b,c,d,e=map(int,E['ainvs'])
    B,C,D=(a*a+4*b,8*(a*c+2*d),16*(c*c+4*e)) if index==9196 else (0,d,e)
    data=[Q(x)*(4 if index==9196 else 1) for j,(x,_) in enumerate(E['points']) if mask>>j&1]
    poly,k,h=INDEX[index]
    bad=list(map(int,E['bad_primes']))
    a='*'.join(f'({t.numerator}-{t.denominator}*x)' for t in data)
    # Use actual PARI prime ideals in the original cubic field, and local Hilbert symbols.
    gpjob=f"""default(nbthreads,1);
P=x^3+({B})*x^2+({C})*x+({D});
K=nfinit([P,{bad}]);T=Mod((x-({h}))/({k}),P);
A=Mod({a},P);
dosign(p)={{
 foreach(idealprimedec(K,p),q,
  if(q[4]==1,
   if(idealval(K,q[2],q)!=1,error("uniformizer"));
   my(v=idealval(K,T,q),r=if(v<0,p,lift(nfmodpr(K,T,q))));
   print(p," ",r," ",v," ",q[3]," ",nfhilbert(K,A,q[2],q))
  )
 )
}};
foreach({bad},p,dosign(p));
forprime(p=353,997,dosign(p));
"""
    job=subprocess.run([gp,'-fq','-s','64000000'],input=gpjob,capture_output=True,text=True,check=True)
    if job.stderr:raise ArithmeticError(job.stderr)
    from powers import getchi
    bit=getchi(index)
    count=0
    denom=1
    for line in job.stdout.splitlines():
        p,r,v,e,sign=map(int,line.split())
        need(0<=r<=p and sign in (1,-1))
        if r==p:
            need(-v==valuation(poly[3],p)>0)
            denom*=p**(-v)
            need(e==next(j for j,a in enumerate(reversed(poly)) if a%p))
        else:
            A,B,C,D=poly
            need(((D*r+C)*r*r+B*r+A)%p==0)
            need(e==(1 if (3*D*r*r+2*C*r+B)%p else (2 if (3*D*r+C)%p else 3)))
        need(sign==(-1)**bit(p,r))
        count+=1
    need(count>40 and denom==abs(poly[3]))
    print(index,'mask',hex(mask),count,'matching prime-ideal characters')

def signature(index):
    rank={9196:2, 9197:3}[index]
    fpath=ROOT/'upper'/f'full-{index}.txt.gz'
    wpath=ROOT/'descent'/f'icarm{index}.witness.json.gz'
    if not wpath.exists():wpath=ROOT/'upper'/wpath.name
    with gzip.open(wpath,'rt') as w:
        R=json.load(w)['relations']
    with gzip.open(fpath,'rt') as f:
        primes=json.loads(next(f))
        cc=bytes.fromhex(next(f))
        need(len(cc)==len(R)*2)
        def rows():
            for j,x in enumerate(R):
                code=int.from_bytes(cc[2*j:2*j+2],'little')
                if code:yield code,x
            for line in f:
                code,x=line.split()
                yield int(code),x
        A,B,C,D=INDEX[index][0]
        for p,r in primes:
            need(oddprime(p) and p%4==1 and D%p)
            need((((D*r+C)*r+B)*r+A)%p==0 and (3*D*r*r+2*C*r+B)%p)
        values=[[1]*rank for _ in primes]
        for code,x in rows():
            if x.startswith('f:'):
                a,b=int(x[2:]),0
            else:
                a,b=map(int,x.split(':')[0].split(','))
            exps=[(code>>s)&15 for s in range(0,4*rank,4)]
            need(0<code<16**rank and max(exps)<2**rank)
            for (p,r),v in zip(primes,values):
                z=(a-b*r)%p
                need(z)
                for i,j in enumerate(exps):
                    v[i]=v[i]*pow(z,j,p)%p
    bits=[]
    for (p,r),v in zip(primes,values):
        b=sum((pow(z,(p-1)//2,p)==p-1)<<i for i,z in enumerate(v))
        print(index,'test',p,r,'products',v,'bitmask',b)
        bits.append(b)
    need(len(pivot(bits))==rank)

if __name__=='__main__':
    for i in (9196,9197):
        local(i,sys.argv[1] if len(sys.argv)>1 else 'gp')
        signature(i)
