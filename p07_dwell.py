"""Paper 07: dwell-time model (Eq. 7) by stop type and fare system."""
import numpy as np
SEED = 2026; NB = 20_000
B = {"cash": (3.6, 4.3, 1.0), "card": (3.0, 3.7, 1.0), "alldoor": (2.25, 2.75, 2.0)}
def sim(nb, na, sys_, scale=1.0, nd=None, rng=None):
    lo, hi, ndd = B[sys_]; nd = ndd if nd is None else nd
    toc = rng.uniform(2, 5, NB); Nb = rng.poisson(nb*scale, NB); Na = rng.poisson(na*scale, NB)
    b = rng.uniform(lo, hi, NB); a = rng.uniform(1.4, 2.7, NB)
    T = toc + np.maximum(b*Nb/nd, a*Na/nd)
    return T.mean(), 100*(T > 50).mean(), np.percentile(T, 95)
def table(stops, scale=1.0, nd_all=None, label=""):
    rng = np.random.default_rng(SEED)
    print(label)
    for name, (nb, na) in stops.items():
        row = []
        for s in ("cash", "card", "alldoor"):
            nd = nd_all if (s == "alldoor" and nd_all) else None
            m, sh, p95 = sim(nb, na, s, scale, nd, rng)
            row.append(f"{m:5.1f}s {sh:5.1f}% p95 {p95:4.1f}")
        print(f"  {name:12s}", " | ".join(row))
orig = {"residential": (4, 2), "central": (7, 5), "market": (10, 8), "transfer": (11, 9)}   # volumes used in the revised paper
table(orig, label="BASE volumes (revised paper)")
table(orig, 0.75, label="x0.75"); table(orig, 1.25, label="x1.25")
table(orig, 1.25, nd_all=1.5, label="x1.25, 1.5 channels"); table(orig, 1.0, nd_all=1.5, label="x1.0, 1.5 ch")
