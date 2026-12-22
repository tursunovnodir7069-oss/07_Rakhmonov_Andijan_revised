"""Paper 7: validation of (5) waiting time and (7) dwell time with the field form p07_field_form_uz.xlsx.
Usage: python p07_field_validation.py p07_field_form_uz.xlsx
Odd survey days calibrate, even days validate (sheet column 'Kun')."""
import sys,numpy as np,openpyxl
def rows(ws):
    it=ws.iter_rows(min_row=5,values_only=True)
    return [r for r in it if r[0] is not None and r[1] is not None]
def sec(t): 
    if hasattr(t,'hour'): return t.hour*3600+t.minute*60+t.second
    h=[int(x) for x in str(t).split(':')]; return h[0]*3600+h[1]*60+(h[2] if len(h)>2 else 0)
def err(o,p):
    o,p=np.array(o,float),np.array(p,float); e=p-o
    return f'n={len(o)} bias={e.mean():+.2f} MAE={abs(e).mean():.2f} RMSE={np.sqrt((e**2).mean()):.2f} MAPE={100*np.mean(abs(e)/o):.0f}%'
def main(f):
    wb=openpyxl.load_workbook(f,data_only=True); H={}
    for d,stop,route,arr,*_ in rows(wb['1_Interval']): H.setdefault((d,stop,route),[]).append(sec(arr))
    W={}
    for d,stop,route,came,board,*_ in rows(wb['2_Kutish']): W.setdefault((d,stop,route),[]).append((sec(board)-sec(came))/60)
    print('Equation (5): observed mean wait against H/2(1+CV^2)'); O=[];P=[];cv=[]
    for k,a in sorted(H.items()):
        h=np.diff(np.sort(a))/60
        if len(h)<5: print(k,'fewer than 5 headways, skipped'); continue
        c=h.std(ddof=1)/h.mean(); cv.append(c); g=np.random.default_rng(2026); b=[(lambda x:x.std(ddof=1)/x.mean())(g.choice(h,len(h))) for _ in range(2000)]
        m=h.mean()/2*(1+c*c); w=W.get(k); print(k,f'n={len(h)} H={h.mean():.1f} min CV={c:.2f} [{np.percentile(b,2.5):.2f}; {np.percentile(b,97.5):.2f}] wait model={m:.1f}',f'observed={np.mean(w):.1f} (n={len(w)})' if w else 'no waits')
        if w: O.append(np.mean(w)); P.append(m)
    if cv: print(f'mean CV_H = {np.mean(cv):.2f}')
    if O: print('errors, min:',err(O,P))
    R=[r for r in rows(wb['3_Toxtash'])]
    if not R: return
    d,pay,nb,na,t=[np.array(x) for x in zip(*[(int(r[0]),r[3],float(r[4]),float(r[5]),float(r[6])) for r in R])]
    print('Equation (7): dwell time, s. Fit on odd days, test on even days')
    for q in sorted(set(pay)):
        c=(pay==q)&(d%2==1); v=(pay==q)&(d%2==0)
        if c.sum()<10 or v.sum()<5: print(q,'too few observations: calibration',c.sum(),'validation',v.sum()); continue
        best=min(((np.mean((toc+np.maximum(b*nb[c],a*na[c])-t[c])**2),toc,b,a) for toc in np.arange(1,8.1,.5) for b in np.arange(.5,7.1,.1) for a in np.arange(.5,4.1,.1)))
        _,toc,b,a=best; print(q,f'fitted t_oc={toc:.1f} b={b:.1f} a={a:.1f};','validation',err(t[v],toc+np.maximum(b*nb[v],a*na[v])))
        lit={'naqd':3.95,'karta':3.35}.get(str(q).lower())
        if lit: print('   literature values of the paper:',err(t[pay==q],3.5+np.maximum(lit*nb[pay==q],2.05*na[pay==q])))
if __name__=='__main__': main(sys.argv[1])
