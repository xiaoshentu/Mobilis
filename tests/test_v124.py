"""v1.71.2: fixes found while checking the Mobilis 2 manuscript —
(1) rates without detailed balance (mlj0): exact_mobility refuses them, the zero-field mobility is the linear response
    of the stationary master equation and the drift without field is subtracted from μ(F);
(2) film-density: clusters of the void grid touching across the periodic x / y faces are joined with union–find;
(3) tg-fit on bulk-run output: unbinned cooling curve next to bulk.json, R²–T window reduced to the data range,
    bounded hyperbola with a reason when it fails."""
import json
import os
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

from test_v86 import cubic  # noqa: E402

from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import tgfit as G  # noqa: E402
from mobility_tool.bulk import merge_periodic_labels  # noqa: E402


def mlj0_checks():
    T = 300.0
    net = cubic(n=12, nz=12, sig=0.06, seed=4)
    # reversible rates: linear response = homogenization, no drift without field
    ex = K.exact_mobility(net, *K.edge_rates(net, 0.2, 0.05, T, "mlj"), T)
    lr = K.linear_response_mobility(net, 0.2, 0.05, T, "mlj")
    for a in (0, 1):
        assert abs(lr["mu_tensor_cm2_Vs"][a][a] / ex["mu_tensor_cm2_Vs"][a][a] - 1) < 1e-5, (lr, ex)
    assert np.linalg.norm(lr["zero_field_drift_cm_s"]) < 1e-6 * ex["mu_inplane"] * 1e3
    assert K.detailed_balance_error(net, *K.edge_rates(net, 0.2, 0.05, T, "marcus")[:2],
                                    K.edge_rates(net, 0.2, 0.05, T, "marcus")[3], T) < 1e-9
    # mlj0: refused by the homogenization solver
    e0 = K.edge_rates(net, 0.2, 0.05, T, "mlj0")
    try:
        K.exact_mobility(net, *e0, T)
        raise AssertionError("mlj0 accepted by exact_mobility")
    except ValueError as e:
        assert "detailed balance" in str(e)
    # linear response independent of the step, drift without field, lower than mlj (slower uphill hops)
    a = K.linear_response_mobility(net, 0.2, 0.05, T, "mlj0", dF=3e2)["mu_tensor_cm2_Vs"]
    b = K.linear_response_mobility(net, 0.2, 0.05, T, "mlj0", dF=3e3)["mu_tensor_cm2_Vs"]
    assert np.allclose(a[:2, :2], b[:2, :2], rtol=1e-3, atol=1e-12), (a, b)
    out, _ = K.solve(net, 0.2, 0.05, T, "mlj0")
    assert out["method"] == "linear response" and out["mu_inplane"] < 0.9 * ex["mu_inplane"], (out["mu_inplane"], ex)
    v0 = K.drift_velocity(net, *e0, T)
    assert np.linalg.norm(v0) > 0
    # μ(F) with v0 subtracted tends to the linear response at weak field
    F = (1e3, 0.0, 0.0)
    ss = K.steady_state_mobility(net, *K.edge_rates(net, 0.2, 0.05, T, "mlj0", field=F), F, T, v0=v0)
    assert abs(ss["mu_field"] / out["mu_tensor_cm2_Vs"][0][0] - 1) < 0.02, (ss["mu_field"], out["mu_tensor_cm2_Vs"])
    rows = K.temperature_scan(net, 0.2, 0.05, [250.0, 300.0], "mlj0")
    assert all(r_["mu_inplane"] > 0 for r_ in rows)


def void_checks():
    from scipy import ndimage
    V = np.zeros((10, 10, 1), bool)
    V[9, 2:8, 0] = True              # one void on the x = end face touches two voids on the x = 0 face
    V[0, 2:3, 0] = True
    V[0, 6:7, 0] = True
    lab, nl = ndimage.label(V)
    lab = merge_periodic_labels(lab, nl)
    ids, cnt = np.unique(lab[lab > 0], return_counts=True)
    assert len(ids) == 1 and cnt.max() == 8, (ids, cnt)
    V = np.zeros((6, 6, 2), bool)    # chain across x, then y; a separate cluster across y
    V[0, 0, 0] = V[5, 0, 0] = V[5, 5, 0] = V[2, 5, 1] = V[2, 0, 1] = True
    lab, nl = ndimage.label(V)
    assert len(np.unique(merge_periodic_labels(lab, nl)[lab > 0])) == 2


def tg_checks():
    # the 25 K table of the TAPC bulk glass (bulk.json of 2026-11-29): R²–T now fits with a reduced window
    tapc = np.array([[312.5, 1.0028], [337.5, 0.9954], [362.5, 0.9887], [387.5, 0.9795], [412.5, 0.9708],
                     [437.5, 0.9616], [462.5, 0.9516], [487.5, 0.9323], [512.5, 0.9175], [537.5, 0.9015],
                     [562.5, 0.8822], [587.5, 0.8573]])
    res = G.analyse(tapc[:, 0], tapc[:, 1], (200.0,), 50, 1)
    r2 = res["methods"]["r2"]
    assert r2 and r2["window_requested_K"] == 200.0 and r2["window_K"] == 100.0 and abs(r2["Tg_K"] - 459) < 5, r2
    assert res["methods"]["hyperbola"] is None and "melt branch" in res["notes"]["hyperbola"]
    # a bulk-run folder with the raw cooling curve: read unbinned (5 K bins), all three methods fit
    rng = np.random.default_rng(2)
    t = np.linspace(0, 3000, 3001)
    TT = 600 - 0.1 * t + rng.normal(0, 3, t.size)
    rho = np.where(TT < 455, 1.0 - 3.3e-4 * (TT - 455), 1.0 - 7.3e-4 * (TT - 455)) * 1000 + rng.normal(0, 2, t.size)
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, G.RAW_XVG), "w") as fh:
            fh.write('@ s0 legend "Temperature"\n@ s1 legend "Density"\n')
            fh.writelines(f"{a:.1f} {b:.3f} {c:.3f}\n" for a, b, c in zip(t, TT, rho))
        json.dump({"rho_T_cooling": tapc.tolist(), "density_g_cm3": 1.0}, open(os.path.join(d, "bulk.json"), "w"))
        T2, r2_ = G.read_rho_T(os.path.join(d, "bulk.json"))
        assert len(T2) > 50
        res = G.analyse(T2, r2_, (200.0,), 30, 1)
        for k in ("two-line", "r2", "hyperbola"):
            assert res["methods"][k] and abs(res["methods"][k]["Tg_K"] - 455) < 12, (k, res["methods"][k])


def main():
    t0 = time.time()
    mlj0_checks()
    void_checks()
    tg_checks()
    print(f"test_v124 ok ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
