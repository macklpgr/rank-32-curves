\\ Match each degree-one prime in the monic field to its binary cubic
\\ projective root. Compute the unramified Frobenius bit two ways.
sample()={
  my(F=x^3+B*x^2+C*x+D,K=nfinit([F,bad]),G=Polrev(poly),u=1,alpha,primes=List(),fac,val,r,degree,b,c,sc,den,tt);
  if(K.disc!=poldisc(G) || subst(F,x,A*x+H)*pollead(G)!=A^3*G,error("cubic identity"));
  alpha=nfalgtobasis(K,(x-H)/A);
  forprime(p=2,349,listput(primes,p));
  foreach(bad,p,listput(primes,p));
  foreach(tests,q,listput(primes,q[1]));
  for(i=1,#X,
    if(bittest(mask,i-1),
      u=nfeltmul(K,u,numerator(X[i])-denominator(X[i])*x);
      foreach([Y[i],denominator(X[i])],n,
        fac=factor(n);
        if(factorback(fac)!=n,error("partial"));
        for(j=1,matsize(fac)[1],listput(primes,fac[j,1])))));
  foreach([abs(A),abs(pollead(G))],n,fac=factor(n);for(j=1,matsize(fac)[1],listput(primes,fac[j,1])));
  foreach(Set(Vec(primes)),p,
    if(!isprime(p),error("prime"));
    tt=0;
    foreach(idealprimedec(K,p),pr,
      if(pr[4]==1,
        val=nfeltval(K,alpha,pr);
        if(val<0,r=p;tt-=val, r=nfmodprlift(K,nfmodpr(K,alpha,pr),pr)%p);
        if(r==p,
          if(pollead(G)%p,error("not infinity")),
          if(subst(G,x,r)%p || nfeltval(K,nfeltadd(K,alpha,-r),pr)<1,error("not a root")));
        if(nfeltval(K,u,pr)%2,error("odd valuation"));
        b=1-nfislocalpower(K,pr,u,2);
        c=(1-nfhilbert(K,u,pr[2],pr))/2;
        if(nfeltval(K,pr[2],pr)!=1 || b!=c,error("uniformizer check"));
        print(p," ",r," ",pr[3]," ",val," ",b)));
    if(tt!=valuation(pollead(G),p),error("denominator")));
};
