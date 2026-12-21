"""Paper 07: stochastic bus-corridor simulation comparing no control, schedule-based
holding and headway-based holding. Illustrative corridor; all parameters are
assumptions because no AVL data exist for Andijan."""
import numpy as np, json

P = dict(S=20, H=15*60.0, T_end=6*3600.0, warm=2.5*3600, link_mean=90.0, link_cv=0.25,
         lam=0.40/60, toc=(2, 5), b=(3.6, 4.3), a=(1.4, 2.7), disp_sd=60.0,
         ctrl_stops=(4, 8, 12, 16), alpha=0.8, slack=0.10, reps=30, seed=2026, cap=90)

def run(strategy, seed, p=P, timetable=None, alpha=None):
    alpha = p["alpha"] if alpha is None else alpha
    rng = np.random.default_rng(seed)
    S, H = p["S"], p["H"]
    n_bus = int(p["T_end"] // H) + 1
    nominal = np.arange(n_bus)*H
    disp = nominal + rng.normal(0, p["disp_sd"], n_bus)
    sig = np.sqrt(np.log(1+p["link_cv"]**2))
    links = rng.lognormal(np.log(p["link_mean"]) - sig**2/2, sig, (n_bus, S))
    pax = []
    for s in range(S-1):
        k = rng.poisson(p["lam"]*p["T_end"]*1.5)
        pax.append((np.sort(rng.uniform(0, p["T_end"]*1.5, k)), rng.integers(s+1, S, k)))
    toc = rng.uniform(*p["toc"], (n_bus, S)); bb = rng.uniform(*p["b"], (n_bus, S)); aa = rng.uniform(*p["a"], (n_bus, S))
    arr = disp.copy(); onboard = [[] for _ in range(n_bus)]
    waits, hold_pax = [], 0.0
    ptr = [0]*S; arr_at = np.zeros((n_bus, S))
    for s in range(S):
        order = np.argsort(arr, kind="stable"); last_dep = -np.inf
        for i in order:
            A = arr[i]
            na = sum(1 for d in onboard[i] if d == s)
            onboard[i] = [d for d in onboard[i] if d != s]
            nb = 0
            if s < S-1:
                t, d = pax[s]; j0 = ptr[s]; j1 = np.searchsorted(t, A, side="right")
                j1 = min(j1, j0 + max(0, p["cap"] - len(onboard[i])))
                onboard[i].extend(d[j0:j1].tolist())
                waits.extend([(A - tt, A) for tt in t[j0:j1]])
                nb = j1 - j0; ptr[s] = j1
            D = A + toc[i, s] + max(bb[i, s]*nb, aa[i, s]*na)
            D0 = D
            if s in p["ctrl_stops"]:
                if strategy == "schedule":
                    D = max(D, nominal[i] + timetable[s])
                elif strategy == "headway" and np.isfinite(last_dep):
                    D = max(D, last_dep + alpha*H)
            if p["warm"] < A < p["T_end"]: hold_pax += (D - D0)*len(onboard[i])
            arr_at[i, s] = A; last_dep = max(last_dep, D)
            if s < S-1: arr[i] = D + links[i, s]
    cvs, pred, wst = [], [], []
    for s in range(S-1):
        t = np.sort(arr_at[:, s]); inw = (t > p["warm"]) & (t < p["T_end"])
        h = (t[1:] - t[:-1])[inw[1:]]   # headway preceding each bus arriving in the window
        cv = h.std()/h.mean(); cvs.append(cv)
        pred.append(h.mean()/2*(1+cv**2))
    w = np.array([x[0] for x in waits if p["warm"] < x[1] < p["T_end"]])
    win = (nominal > p["warm"]) & (nominal < p["T_end"] - 2400)
    run_time = (arr_at[:, S-1] - disp)[win]
    offs = (arr_at - disp[:, None])[win].mean(axis=0)
    return dict(cv=float(np.mean(cvs)), cv_last=float(cvs[-1]), wait=w.mean()/60,
                pred=float(np.mean(pred))/60, p95=float(np.percentile(w, 95))/60,
                hold=hold_pax/len(w)/60, trip=float(run_time.mean())/60), offs

def timetable(p=P, n=20):
    offs = np.mean([run("none", 90_000+r, p)[1] for r in range(n)], axis=0)
    return offs*(1+p["slack"])

def experiment(p=P, alphas=(0.8,)):
    tt = timetable(p)
    out = {}
    strategies = [("none", None), ("schedule", None)] + [("headway", a) for a in alphas]
    for strat, a in strategies:
        rows = [run(strat, p["seed"]+r, p, tt, a)[0] for r in range(p["reps"])]
        key = strat if a is None else f"headway_{a}"
        out[key] = {k: (float(np.mean([r[k] for r in rows])),
                        float(1.96*np.std([r[k] for r in rows], ddof=1)/np.sqrt(len(rows)))) for k in rows[0]}
    return out

if __name__ == "__main__":
    import sys
    res = experiment(alphas=(0.7, 0.8, 0.9))
    for k, v in res.items():
        print(f"{k:12s} " + "  ".join(f"{m}={v[m][0]:.3f}±{v[m][1]:.3f}" for m in v))
    # paired differences in waiting time
    tt = timetable()
    d1 = [run("headway", P["seed"]+r, P, tt, 0.8)[0]["wait"] - run("none", P["seed"]+r, P, tt)[0]["wait"] for r in range(P["reps"])]
    d2 = [run("headway", P["seed"]+r, P, tt, 0.8)[0]["wait"] - run("schedule", P["seed"]+r, P, tt)[0]["wait"] for r in range(P["reps"])]
    from scipy import stats
    for nm, d in (("HH-NC", d1), ("HH-SH", d2)):
        print(nm, np.mean(d), 1.96*np.std(d, ddof=1)/np.sqrt(len(d)), stats.wilcoxon(d).pvalue)
