"""Paper 7: independent checks - scenario Monte Carlo, dwell model, integer rounding, corridor simulation (seed 2026)."""
import numpy as np, sys
from scipy.stats import chi2_contingency, wilcoxon, t as tdist
rng=np.random.default_rng(2026)
# --- scenario of Sect. 2.4
n=1_000_000; W=20.2; c0=rng.uniform(.7,1,n); c1=rng.uniform(.3,.5,n); r=rng.uniform(0,.2,n); Q=368.9*rng.uniform(.9,1.1,n)
H0=2*W/(1+c0**2); W1=H0*(1-r)/2*(1+c1**2); s=W-W1
print('H0 mean %.2f median %.2f | W1 mean %.2f median %.2f P5-95 %s | saving %.2f (%.0f%%) %s | PH mean %.1f med %.1f %s'%(H0.mean(),np.median(H0),W1.mean(),np.median(W1),np.percentile(W1,[5,95]).round(1),s.mean(),100*s.mean()/W,np.percentile(s/W*100,[5,95]).round(0),(Q*s/60).mean(),np.median(Q*s/60),np.percentile(Q*s/60,[5,95]).round(1)))
for c in(1,.7,.5,.3): print('CV',c,'saving %.0f%%'%(100*(1-((1-r)*(1+c1**2)/(1+c**2)).mean())),end=' ')
# --- two-sample thresholds
O=np.array([30,89,67,23]); p=np.array([.35,.36,.19,.10])
def pv(m,rd):
    x=p*m
    if rd=='nearest':
        x=np.floor(p*m); f=p*m-x; k=int(round(m-x.sum())); x[np.argsort(-f)[:k]]+=1
    return chi2_contingency(np.array([O,x]),correction=False)[1]
for rd in('fractional','nearest'):
    for a in(.05,.001):
        ok=[pv(m,rd)<a for m in range(10,400)]; last=max([i for i,v in enumerate(ok) if not v]); print(rd,a,'significant for every n0 >=',last+11)
# --- dwell
def dwell(b,a,Nb,Na,nd,k=200000):
    B=rng.poisson(Nb,k);A=rng.poisson(Na,k); return rng.uniform(2,5,k)+np.maximum(rng.uniform(*b,k)*B/nd,rng.uniform(1.4,2.7,k)*A/nd)
for sc in(1,1.25):
    for nm,b,nd in(('cash',(3.6,4.3),1),('card',(3,3.7),1),('all',(2.25,2.75),2),('all1.5',(2.25,2.75),1.5),('all1.0',(2.25,2.75),1.)):
        print(sc,nm,[(round(x.mean(),1),round(100*(x>50).mean(),2)) for x in(dwell(b,0,sc*u,sc*v,nd) for u,v in((4,2),(7,5),(10,8),(11,9)))])
# --- corridor
S=36;CTRL=(6,12,18,24,30);CAP=90
def corridor(seed,strat,H=15.,dsd=3.,cv=.35,lam=.3,beta=.9,nt=42,maxhold=None,align=False,rules=None,extra=None):
    # align=True uses the accounting rules of p07_holding.py: demand starts at 0, no trips beyond stop S, passengers
    # board only if present on arrival, waits are counted by boarding time, window 2.5-6 h
    # rules: subset of {'start','board','count'} to switch these accounting rules one by one (default: all if align)
    # extra: optional dict that receives the shares of passengers left behind and never served
    rules={'start','board','count'} if align else set(rules or ()); a_start,a_board,a_count=('start' in rules,'board' in rules,'count' in rules)
    g=np.random.default_rng([2026,seed]); T=nt*H
    sl=np.sqrt(np.log(1+cv**2)); link=1.5*np.exp(sl*g.standard_normal((nt,S))-sl**2/2)
    disp=np.arange(nt)*H+np.clip(dsd*g.standard_normal(nt),-H/2+.1,H/2-.1); disp.sort()
    toc=g.uniform(2,5,(nt,S))/60; b=g.uniform(3.6,4.3,(nt,S))/60; al=g.uniform(1.4,2.7,(nt,S))/60
    h0=0. if a_start else H; arr=[np.sort(g.uniform(-h0,T,g.poisson(lam*(T+h0)))) for _ in range(S)]; dst=[g.integers(s+1,S+1,len(arr[s])) if s<S-1 else np.full(len(arr[s]),S) for s in range(S)]
    if a_start: arr[S-1]=arr[S-1][:0]; dst=[g.integers(s+1,S,len(arr[s])) if s<S-1 else np.zeros(0,int) for s in range(S)]
    left=[set() for _ in range(S)]; ptr=[0]*S; prev=np.full(S,-1e9); dep=np.full((nt,S),np.nan); run=1.5+.0
    waits=[];holds=[];loads=np.zeros((nt,S)); W0,W1=150,360 if a_count else 510
    board_run=None; rt=[]; tt_link=1.5; 
    dw=(3.5+3.95*lam*H)/60; sched=lambda k,s:k*H+(s*(tt_link+dw))*1.10+dw
    for k in range(nt):
        t=disp[k]; on=np.zeros(S+1,int); L=0
        for s in range(S):
            if s: t+=link[k,s]
            t=max(t,prev[s]+.05) # no overtaking: joins the platform after the bus ahead has left
            off=on[s]; L-=off; bd=0; tb=t; A=arr[s]
            fin=t+toc[k,s]+al[k,s]*off
            while ptr[s]<len(A) and L<CAP:
                tn=t+toc[k,s]+b[k,s]*bd
                if A[ptr[s]]<=(t if a_board else max(tn,t+toc[k,s])): 
                    if W0<=(t if a_count else A[ptr[s]])<W1: waits.append(max(0,t-A[ptr[s]]))
                    on[dst[s][ptr[s]]]+=1; ptr[s]+=1; bd+=1; L+=1
                else: break
            fin=max(fin,t+toc[k,s]+b[k,s]*bd); h=0
            if strat!='none' and s in CTRL:
                tgt=prev[s]+beta*H if strat=='head' else sched(k,s)
                h=max(0,tgt-fin)
                if maxhold: h=min(h,maxhold)
                if W0<=fin<W1: holds.append((h*L,bd))
                while not a_board and ptr[s]<len(A) and L<CAP and A[ptr[s]]<=fin+h:  # passengers arriving while the bus is held board at once
                    if W0<=(t if a_count else A[ptr[s]])<W1: waits.append(max(0,t-A[ptr[s]]))
                    on[dst[s][ptr[s]]]+=1; ptr[s]+=1; L+=1
            t=fin+h; prev[s]=t; dep[k,s]=t; loads[k,s]=L
            if L>=CAP: left[s].update(range(ptr[s],int(np.searchsorted(A,t,side='right'))))
        rt.append((disp[k],t-disp[k]))
    cvs=[];w5=[]
    for s in range(S):
        d=dep[:,s]; hh=np.diff(d); m=(d[1:]>W0)&(d[1:]<W1); q=hh[m]; cvs.append(q.std()/q.mean()); w5.append(q.mean()/2*(1+cvs[-1]**2))
    waits=np.array(waits); npax=len(waits)
    if extra is not None:
        inw=[np.flatnonzero((arr[s]>=150)&(arr[s]<510)) for s in range(S)]; nw=sum(map(len,inw))
        extra['left']=sum(sum(1 for i in v if i in left[s]) for s,v in enumerate(inw))/nw; extra['unserved']=sum((v>=ptr[s]).sum() for s,v in enumerate(inw))/nw
    return np.mean(cvs),cvs[-1],waits.mean(),np.mean(w5),np.percentile(waits,95),sum(h for h,_ in holds)/npax,np.mean([x for a,x in rt if W0<a<W1])
def table(**kw):
    R={}
    for nm,st,be in(('none','none',0),('sched','sched',0),('b0.8','head',.8),('b0.9','head',.9)):
        R[nm]=np.array([corridor(i,st,beta=be,**kw) for i in range(30)]); print('  ',nm,R[nm].mean(0).round(2))
    for nm in('sched','b0.8','b0.9'):
        d=R['none'][:,2]-R[nm][:,2]; h=tdist.ppf(.975,29)*d.std(ddof=1)/30**.5; g=2*d-(R[nm][:,5]); print('   saving',nm,round(d.mean(),2),'+-',round(h,2),'%.0f%%'%(100*d.mean()/R['none'][:,2].mean()),'gen.cost',round(g.mean(),2))
    return R
if __name__=='__main__':
    print('\ncols cv_mean cv_last wait eq5 p95 hold/pax run')
    for lab,kw in(('base',{}),('dsd5',dict(dsd=5)),('cv.25',dict(cv=.25)),('demand1.67',dict(lam=.5)),('hold<=3min',dict(maxhold=3.)),('base, aligned',dict(align=True)),('demand1.67, aligned',dict(lam=.5,align=True))): print(lab);table(**kw)
    # scenario with the headway CV measured in other cities (Chicago 0.4-0.8, median 0.59)
    g=np.random.default_rng(2026); k=1_000_000; a=g.uniform(.3,.5,k); q=g.uniform(0,.2,k)
    for nm,b in(('U(0.4,0.8)',g.uniform(.4,.8,k)),('U(0.7,1.0)',g.uniform(.7,1,k))):
        x=100*(1-(1-q)*(1+a*a)/(1+b*b)); print(nm,'saving %.1f%%'%x.mean(),np.percentile(x,[5,95]).round(0))
