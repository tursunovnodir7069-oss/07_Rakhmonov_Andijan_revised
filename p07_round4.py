"""Paper 07, round-4 checks: (a) exact two-sample test for the thresholds of Sect. 3.2;
(b) decomposition of the overload wait of Sect. 3.5; (c) sampling error of the headway CV (Sect. 4)."""
import numpy as np
from itertools import product
from math import lgamma,exp
from scipy.stats import chi2_contingency
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()): import p07_checks as c
O=c.O; p=c.p
def rounded(m):                       # largest-remainder rounding of the 2018 shares
    x=np.floor(p*m+1e-9); f=p*m-x; k=int(round(m-x.sum())); x[np.argsort(-f,kind='stable')[:k]]+=1; return x.astype(int)
def exact(m):
    """conditional exact test of the 2x4 table (all tables with the same margins): Fisher-Freeman-Halton p and exact chi-square p"""
    y=rounded(m); C=O+y; N=C.sum(); lb=lambda n,k:lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)
    a,b,d=np.meshgrid(*(np.arange(min(q,m)+1) for q in C[:3]),indexing='ij'); e=m-a-b-d; ok=(e>=0)&(e<=C[3]); T=np.stack([v[ok] for v in(a,b,d,e)],1)
    L=[np.array([lb(q,k) for k in range(q+1)]) for q in C]; lp=sum(L[i][T[:,i]] for i in range(4))-lb(N,m); pr=np.exp(lp)
    E=C*m/N; x2=((T-E)**2/E).sum(1); lo=sum(L[i][y[i]] for i in range(4))-lb(N,m); xo=((y-E)**2/E).sum()
    return pr[lp<=lo+1e-9].sum(),pr[x2>=xo-1e-9].sum(),(np.array([C*m/N,C*O.sum()/N])<5).sum()
if __name__=='__main__':
    print('n0: exact Fisher p, exact chi2 p, asymptotic p, expected counts < 5')
    for m in(28,31,79,82): f,x,k=exact(m); print(m,rounded(m),'%.4f %.4f %.4f'%(f,x,chi2_contingency(np.array([O,rounded(m)]),correction=False)[1]),k)
    R={m:exact(m)[:2] for m in range(10,131)}
    for j,nm in((0,'Fisher'),(1,'exact chi2')):
        for a in(.05,.001): print(nm,a,'significant for every n0 >=',max(m for m in R if R[m][j]>=a)+1,'(checked up to 130)')
    print('\noverload 1.67x, no control, 30 replications: mean wait, min')
    for ru in((),('start',),('board',),('count',),('start','board'),('start','board','count')):
        ex=[{} for _ in range(30)]; w=np.array([c.corridor(i,'none',lam=.5,rules=ru,extra=ex[i])[2] for i in range(30)])
        print(ru or 'none','%.1f +- %.1f'%(w.mean(),2.045*w.std(ddof=1)/30**.5),'left behind %.0f%%, not served by the end %.1f%%'%(100*np.mean([e['left'] for e in ex]),100*np.mean([e['unserved'] for e in ex])))
    ex=[{} for _ in range(30)]; [c.corridor(i,'none',extra=ex[i]) for i in range(30)]; print('base demand: left behind %.1f%%'%(100*np.mean([e['left'] for e in ex])))
    print('demand of one bus headway along the route: %.0f / %.0f passengers'%(36*.3*15,36*.5*15))
    print('\nrelative SE of CV, normal independent headways, CV 0.7, n 200: %.1f%%'%(100*np.sqrt((.5+.49)/200)))
    g=np.random.default_rng(2026)
    for nm,s in(('gamma',g.gamma(1/.49,.49,(20000,200))),('lognormal',np.exp(np.sqrt(np.log(1.49))*g.standard_normal((20000,200))))):
        v=s.std(1,ddof=1)/s.mean(1); print(nm,'%.1f%%'%(100*v.std()/.7))
