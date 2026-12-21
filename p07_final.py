"""Final experiment for Paper 07 Sect. 3.5 (Table 4)."""
import numpy as np, copy, json
from scipy import stats
import p07_holding as m
BASE = copy.deepcopy(m.P)
BASE.update(dict(S=36, lam=0.3/60, H=15*60.0, link_cv=0.35, disp_sd=180.0, cap=90, ctrl_stops=(6,12,18,24,30), reps=30))
ALPHA_W = 2.0   # waiting-time weight relative to in-vehicle time (upper end of [17])
def evaluate(p, tag):
    tt = m.timetable(p)
    strat = [("none", None), ("schedule", None), ("headway", 0.8), ("headway", 0.9)]
    res = {}
    for s, a in strat:
        res[(s, a)] = [m.run(s, p["seed"]+r, p, tt, a)[0] for r in range(p["reps"])]
    out = {}
    for k, rows in res.items():
        d = {f: (float(np.mean([r[f] for r in rows])), float(1.96*np.std([r[f] for r in rows], ddof=1)/np.sqrt(len(rows)))) for f in rows[0]}
        out[f"{k[0]}_{k[1]}"] = d
    nc = res[("none", None)]
    for k, rows in res.items():
        if k[0] == "none": continue
        dw = np.array([r["wait"] - q["wait"] for r, q in zip(rows, nc)])
        dg = np.array([ALPHA_W*(r["wait"] - q["wait"]) + r["hold"] for r, q in zip(rows, nc)])
        out[f"{k[0]}_{k[1]}"]["d_wait_vs_none"] = (float(dw.mean()), float(1.96*dw.std(ddof=1)/np.sqrt(len(dw))), float(stats.wilcoxon(dw).pvalue))
        out[f"{k[0]}_{k[1]}"]["d_gen_vs_none"] = (float(dg.mean()), float(1.96*dg.std(ddof=1)/np.sqrt(len(dg))), float(stats.wilcoxon(dg).pvalue))
    sh = res[("schedule", None)]
    for a in (0.8, 0.9):
        hh = res[("headway", a)]
        dg = np.array([ALPHA_W*(r["wait"]-q["wait"]) + r["hold"] - q["hold"] for r, q in zip(hh, sh)])
        out[f"headway_{a}"]["d_gen_vs_schedule"] = (float(dg.mean()), float(1.96*dg.std(ddof=1)/np.sqrt(len(dg))), float(stats.wilcoxon(dg).pvalue))
    print("==", tag)
    for k, v in out.items():
        print(f"  {k:14s} " + "  ".join(f"{f}={v[f][0]:.2f}±{v[f][1]:.2f}" + (f"(p={v[f][2]:.3g})" if len(v[f]) > 2 else "") for f in v))
    return out
allres = {"base": evaluate(BASE, "base")}
for tag, upd in [("terminal_sd300", dict(disp_sd=300.0)), ("demand_x1.67_capacity", dict(lam=0.5/60)), ("link_cv0.25", dict(link_cv=0.25))]:
    p = copy.deepcopy(BASE); p.update(upd); allres[tag] = evaluate(p, tag)
json.dump(allres, open("p07_holding_results.json", "w"), indent=1)
