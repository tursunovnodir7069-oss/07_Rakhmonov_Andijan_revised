"""Paper 07 (Andijan): survey statistics, interval-censored lognormal fits,
two-sample sensitivity, Monte Carlo waiting-time scenario and dwell-time model.
All numbers of Sects. 3.2-3.4 are reproduced from aggregated class counts."""
import numpy as np
from scipy import stats, optimize

SEED = 2026
import csv, os
_rows = list(csv.DictReader(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "survey_counts.csv"))))
_cls = ["5-10 min", "15-20 min", "20-30 min", ">30 min"]
counts = np.array([int(next(r["n"] for r in _rows if r["question"] == "waiting_time" and r["answer"] == c)) for c in _cls])
n = counts.sum()                              # 209 respondents of the present survey
p2018 = np.array([float(next(r["n"] for r in _rows if r["question"] == "waiting_time_2018_share_percent" and r["answer"] == c)) for c in _cls]) / 100.0

def wilson(k, n, z=1.96):
    p = k / n
    c = (p + z*z/(2*n)) / (1 + z*z/n)
    h = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / (1 + z*z/n)
    return 100*(c-h), 100*(c+h)

print("Wilson bus 153/209:", wilson(153, 209), " daily 173/209?", wilson(173,209))
for k in counts: print("  class", k, round(100*k/n,1), np.round(wilson(k, n),1))

# one-sample chi2 against fixed 2018 shares
E = n*p2018
chi2 = ((counts-E)**2/E).sum(); w = np.sqrt(chi2/n)
print("chi2 GOF", round(chi2,2), "p", stats.chi2.sf(chi2,3), "w", round(w,3))
pear = (counts-E)/np.sqrt(E); adj = (counts-E)/np.sqrt(E*(1-p2018))
print("Pearson res", np.round(pear,2), "adjusted", np.round(adj,2))
# >= 20 min share z-test
p_hat = (67+23)/n; p0 = 0.29
print("z >=20", (p_hat-p0)/np.sqrt(p0*(1-p0)/n))

def two_sample(n0, rounding=False):
    c0 = n0*p2018
    if rounding: c0 = np.round(c0)
    tab = np.vstack([counts, c0])
    chi2, p, dof, _ = stats.chi2_contingency(tab, correction=False)
    return chi2, p, np.sqrt(chi2/tab.sum())
for rnd in (False, True):
    thr05 = next(m for m in range(5, 2000) if all(two_sample(k, rnd)[1] < 0.05 for k in range(m, m+300)))
    thr001 = next(m for m in range(5, 2000) if all(two_sample(k, rnd)[1] < 0.001 for k in range(m, m+300)))
    print("rounding", rnd, "thresholds p<.05:", thr05, " p<.001:", thr001, " n0=100:", np.round(two_sample(100, rnd),4))

# ---------- interval-censored lognormal ----------
def classes(gap=12.5, left=0.0):
    a = np.array([left, gap, 20.0, 30.0]); b = np.array([gap, 20.0, 30.0, np.inf])
    return a, b

def negll(par, cnt, a, b, trunc=None):
    mu, ls = par; s = np.exp(ls)
    F = lambda x: np.where(np.isinf(x), 1.0, np.where(x <= 0, 0.0, stats.norm.cdf((np.log(np.maximum(x,1e-12))-mu)/s)))
    pr = np.clip(F(b)-F(a), 1e-300, None)
    ll = (cnt*np.log(pr)).sum()
    if trunc is not None:   # left truncation at `trunc` min: conditional normalisation
        ll -= cnt.sum()*np.log(1 - stats.norm.cdf((np.log(trunc)-mu)/s))
    return -ll

def fit(cnt, gap=12.5, left=0.0, trunc=None):
    a, b = classes(gap, left)
    r = optimize.minimize(negll, x0=[2.9, np.log(0.4)], args=(cnt, a, b, trunc), method="Nelder-Mead",
                          options=dict(xatol=1e-8, fatol=1e-10, maxiter=4000))
    mu, s = r.x[0], np.exp(r.x[1])
    return mu, s, np.exp(mu), np.exp(mu+s*s/2)

def boot(cnt, B=2000, **kw):
    rng = np.random.default_rng(SEED)
    m = [fit(rng.multinomial(cnt.sum(), cnt/cnt.sum()), **kw)[3] for _ in range(B)]
    return np.percentile(m, [2.5, 97.5])

c18 = 100*p2018   # shares as pseudo-counts (scale does not affect point estimate)
base = fit(counts); base18 = fit(c18)
print("base present mu sigma median mean:", np.round(base,3), " CI", np.round(boot(counts),2))
print("base 2018:", np.round(base18,3))
variants = {"gap10": dict(gap=10.0), "gap15": dict(gap=15.0),
            "trunc5_wrong(no norm)": dict(left=5.0), "trunc5_correct": dict(left=5.0, trunc=5.0)}
for k, kw in variants.items():
    f25 = fit(counts, **kw); f18 = fit(c18, **kw)
    print(f"{k:24s} present mean {f25[3]:.2f} (mu {f25[0]:.3f}, s {f25[1]:.3f})  2018 mean {f18[3]:.2f}  diff {f25[3]-f18[3]:.2f}")
mids = np.array([7.5, 17.5, 25, 37.5])   # class midpoints; the open class >30 min is represented by 37.5 min
mid = (mids*counts).sum()/n; mid18 = (mids*p2018).sum()
print("midpoint means", round(mid,2), round(mid18,2))

# ---------- headway inversion and Monte Carlo (Eq. 5-6) ----------
W0 = base[3]
for cv in (1.0, 0.2): print("implied headway CV", cv, round(2*W0/(1+cv*cv),1))
rng = np.random.default_rng(SEED); N = 10_000
cv0 = rng.uniform(0.7, 1.0, N); cv1 = rng.uniform(0.3, 0.5, N); red = rng.uniform(0, 0.2, N)
Q = 368_900*rng.uniform(0.9, 1.1, N); alpha = rng.uniform(1.5, 2.0, N)
H0 = 2*W0/(1+cv0**2); W1 = H0*(1-red)*(1+cv1**2)/2; sav = W0-W1
dPH = Q*sav/60
print("MC H0", H0.mean().round(1), "W1", W1.mean().round(1), np.percentile(W1,[5,95]).round(1),
      "saving min", sav.mean().round(1), "rel", (sav/W0).mean().round(3), np.percentile(sav/W0,[5,95]).round(2),
      "PH k", (dPH.mean()/1e3).round(1), np.percentile(dPH/1e3,[5,95]).round(1), "eq", (alpha*dPH).mean().round(-3)/1e3)
print("rank corr cv0", stats.spearmanr(cv0, sav)[0].round(2), "red", stats.spearmanr(red, sav)[0].round(2))
for c in (1.0, 0.7, 0.5, 0.3):
    H0c = 2*W0/(1+c*c); W1c = H0c*(1-red)*(1+cv1**2)/2
    print("  CV0 fixed", c, "saving", ((W0-W1c)/W0).mean().round(3))
W0d = W0/1.2; H0d = 2*W0d/(1+cv0**2); W1d = H0d*(1-red)*(1+cv1**2)/2
print("deflated PH k", (Q*(W0d-W1d)/60).mean()/1e3)
