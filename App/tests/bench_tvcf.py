"""Timing and memory of the TVCF correlation function for synthetic molecules with N modes (realistic Duschinsky
mixing between modes of similar frequency):  python tests/bench_tvcf.py 150 300 480"""
import sys, time, numpy as np
try:
    import resource
except ImportError:                 # Windows
    resource = None
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))))
from mobility_tool import tvcf
from scipy.linalg import expm

def synth(n, seed=1):
    rng = np.random.default_rng(seed)
    nh = max(1, n // 8)                                   # C–H stretches
    w_cm = np.sort(np.concatenate([rng.uniform(20, 1700, n - nh), rng.uniform(3000, 3200, nh)]))
    wi = w_cm * tvcf.CM_EV
    wf = wi * (1 + 0.03 * rng.standard_normal(n))
    # Duschinsky mixing between modes of similar frequency (band of width 6 in the sorted order)
    A = np.zeros((n, n))
    for k in range(1, 7):
        v = rng.standard_normal(n - k) * 0.15 / k
        A += np.diag(v, k)
    J = expm(A - A.T)
    S = np.where(w_cm < 1700, rng.exponential(1.2 / n, n), 0.002)
    D = np.sqrt(2 * S / wf)
    return tvcf.Pair(wi, np.abs(wf), J, D)

for n in map(int, sys.argv[1:]):
    p = synth(n)
    t0 = time.time()
    c = tvcf.Correlator(p, 300.0, 500.0, emax=3.0)
    C = c.run({"fc": "fc"})
    t1 = time.time()
    G = np.random.default_rng(2).standard_normal((n, 3)) * 1e-3
    C2 = c.run({"fc": "fc", "mu": ("coord", np.array([0, 0, 1.0]), G)})
    t2 = time.time()
    print(f"N={n}: λ={p.lambda_f():.3f} eV, steps {len(c.t)}, dt {c.dt*0.658:.3f} fs, batch {c.batch}; "
          f"FC {t1-t0:.1f} s, FC+HT(3) {t2-t1:.1f} s"
          + (f", maxRSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB" if resource else ""),
          flush=True)
