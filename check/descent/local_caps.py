"""Elementary local bound for the two rank-32 examples. Requires PARI/GP only to prove primality."""
from pathlib import Path
import json, subprocess, shutil

def need(condition):
    if not condition:
        raise ValueError("arithmetic check failed")

def polynomial(ainvs):
    a,b,c,d,e = map(int,ainvs)
    if (a,b,c)==(0,0,0):
        return 0,d,e
    return a*a + 4*b, 8*(a*c+2*d), 16*(c*c+4*e)

def check(k):
    d = json.loads((Path(__file__).resolve().parent.parent / f'{k}.json').read_text())
    B,C,D = polynomial(d['ainvs'])
    f = lambda x: ((x+B)*x+C)*x+D
    df = lambda x: (3*x+2*B)*x+C
    p0 = {9196:61,9197:31}[k]
    need(all(f(x)%p0 for x in range(p0)))
    disc = B*B*C*C - 4*C**3 - 4*B**3*D - 27*D**2 + 18*B*C*D
    need(disc != 0)
    primes = list(map(int,d['bad_primes']))
    gp = Path(__file__).resolve().with_name('gp-bin') / 'gp'
    exe = gp if gp.exists() else shutil.which('gp')
    result = subprocess.run([exe,'-fq'],input=f'print(apply(isprime,{primes}))\n',
                            capture_output=True,text=True,check=True)
    need(not result.stderr and json.loads(result.stdout)==[1]*len(primes))
    m = abs(disc)
    cost = {}
    for p in primes:
        need(m%p==0)
        j=0
        while m%p==0:
            m//=p
            j+=1
        if p>=350:
            # p >= 5 and discriminant valuation 1 exclude a triple root.
            need(j==1)
            continue
        simple=[r for r in range(p) if f(r)%p==0 and df(r)%p!=0]
        if simple:
            need(len(simple)==1)
            # Q_p times a quadratic algebra. Odd discriminant valuation forces ramification.
            cost[p]=int(j%2==0)
        elif p <= 17 and all(f(x)%p**3!=0 for x in range(p**3)):
            cost[p]=0
        else:
            cost[p]=2
    need(m==1)
    units = 2 if disc>0 else 1
    print(k,'unit dimension',units,'valuation costs',{p:v for p,v in cost.items() if v},
          'total',units+sum(cost.values()))
    need(units+sum(cost.values())=={9196:8,9197:14}[k])
if __name__=='__main__':
    for k in [9196,9197]:
        check(k)
