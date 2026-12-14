"""Revision 1 (EJRH-D-26-05500): confidence interval of the annual correlation,
bootstrap of the yield-erosivity exponent and Monte Carlo partition of yield
uncertainty into formulation, parameter and input-data components.
Inputs are the values of Tables 8 and 10 of the revised manuscript (v1.2)."""
import numpy as np, json
from scipy import stats
R4 = np.array([2033,1842,1912,2273,2253,2219,2423.])
A  = np.array([84.7,76.7,82.6,91.8,91.1,88.1,95.8])
Y  = np.array([583,200,482,1631,776,481,1296.])
n = len(Y)
r, p = stats.pearsonr(A, Y)
z, se = np.arctanh(r), 1/np.sqrt(n-3)
ci = np.tanh([z-1.96*se, z+1.96*se])
t = stats.t.ppf(0.975, n-2); rcrit = t/np.sqrt(n-2+t**2)
lr = stats.linregress(np.log(R4), np.log(Y))
rng = np.random.default_rng(20261214)
bs = [stats.linregress(np.log(R4[i]), np.log(Y[i])).slope
      for i in (rng.integers(0, n, n) for _ in range(20000)) if len(set(i)) >= 3]
loo = [stats.linregress(np.delete(np.log(R4), k), np.delete(np.log(Y), k)).slope for k in range(n)]
T8 = np.array([[550.1,182.5,480.3],[247.9,82.4,216.9],[55.5,18.4,48.4],[95.8,31.8,83.7]])
sdr_forms = np.array([0.163, 0.049, 0.222, 0.189])   # Vanoni, Boyce, USDA-SCS, connectivity
N, base, areafrac = 200000, 85.6, 4277.5/4970.7
def partition(forms):
    logs = {'form_R_LS': np.log(rng.choice(forms, N)),
            'form_SDR': np.log(rng.choice(sdr_forms, N)),
            'form_C': np.log(rng.uniform(0.46, 1.0, N)),
            'param_K': np.log(rng.uniform(1.0, 1.65, N)),
            'param_SDR': rng.uniform(-0.2, 0.2, N),
            'input_rain': 0.552*np.log(1+rng.uniform(-0.15, 0.11, N))}
    tot = sum(logs.values()); v = np.var(tot)
    return {k: float(np.var(x)/v) for k, x in logs.items()}, np.percentile(base*100*areafrac*np.exp(tot), [5,50,95]).tolist()
out = {'r': r, 'p': p, 'r_CI95': ci.tolist(), 'r_crit': rcrit, 'b': lr.slope, 'b_se': lr.stderr,
       'b_boot_2.5_50_97.5': np.percentile(bs, [2.5,50,97.5]).tolist(), 'b_loo': [min(loo), max(loo)],
       'partition_all12': partition((T8/82.4).ravel()), 'partition_retained': partition(np.array([1.0]))}
json.dump(out, open('results/uncertainty_and_exponent.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
