"""Exact lower bound for the prime side with any excluded degree-one primes.
All logs and square roots are enclosed with integer arithmetic."""
from math import isqrt
S=10**16
def twiceatanh(a,b):
    # 0 <= a/b <= 1/3. The omitted tail after 20 terms, times S, is < 1.
    m,n=a,b
    t=0
    for k in range(1,41,2):
        t+=2*S*m//(n*k)
        m*=a*a
        n*=b*b
    return t,t+21
L2=twiceatanh(1,3)
def log(n):
    k=n.bit_length()-1
    r=1<<k
    l,h=twiceatanh(n-r,n+r)
    return k*L2[0]+l,k*L2[1]+h

def weight(p,T):
    # Outward bounds on S times 2 log(p) F(log p)/sqrt(p).
    l,h=log(p)
    a,b=log(T)
    r=isqrt(T*S*S)
    s=r+1
    lo=max(0,((a-h)*(p+1)+2*r)//p-2*S*S//r-1)
    hi=((b-l)*(p+1)+2*s)//p+1-2*S*S//s
    return l*lo//(b+s-S*S//s), h*hi//(a+r-S*S//r-1)+1

def prime_sum(types,T,disc,omit=lambda p:False):
    assert T>1000
    right=log(abs(disc))[1]
    left=0
    known=unknown=cost=0
    slack=[]
    for p,R in types.items():
        if p>=T or not R:continue
        n=len(set(R))
        lo,hi=weight(p,T)
        if omit(p):
            if p*p<=T or n==2 or (len(R)==3 and n==1):
                raise ValueError("only unramified primes above sqrt(T) may be omitted")
            # For 1+2 only one linear factor. For 1+1+1 the product of signs is +1.
            left-=hi
            unknown+=n
        else:
            left+=n*lo
            known+=n
            cost+=min(n,2) if len(R)!=3 else n-1
            if p*p>T and (n==3 or len(R)==1):slack.append((n+1)*hi)
    return left,right,known,unknown,cost,sorted(slack,reverse=True)
