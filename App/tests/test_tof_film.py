# -*- coding: utf-8 -*-
"""TOF of long devices: implicit time stepping against the analytic one-way chain, tangent transit time, films whose
disorder does not repeat along z. Only the new parts."""
import os
import sys

import numpy as np
from scipy.special import gammainc

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from mobility_tool import filmdevice as FD  # noqa: E402
from mobility_tool import filmkmc as K  # noqa: E402
from mobility_tool import stochnet as SN  # noqa: E402


def test_one_way_chain():
    k = 1e9
    for n in (1, 20, 220):                                   # collected fraction: incomplete gamma function
        i, ex = np.arange(n - 1), np.zeros(n)
        ex[-1] = k
        dev = {"i": i, "j": i + 1, "dz": np.full(n - 1, 8.0), "k": np.full(n - 1, k), "exit": ex, "vz_exit": ex * 8,
               "z": np.arange(n) * 8.0, "n": n, "L": n * 8.0}
        p0 = np.zeros(n)
        p0[0] = 1
        t, cur, A = FD.transient(dev, p0, 1e-3 * n / k, 20 * n / k)
        assert np.abs(A - gammainc(n, k * t)).max() < 3e-3, n
        q = np.sum(0.5 * (cur[1:] + cur[:-1]) * np.diff(t))
        assert abs(q - 1) < 0.02, (n, q)                     # Ramo: the current integrates to one charge


def test_tangent():
    t = np.geomspace(1e-3, 1e3, 400)
    cur = np.where(t < 2, (t / 2) ** -0.4, (t / 2) ** -1.6)
    tk, s1, s2, rms = FD.tangent_transit(t, cur, 2.5)
    assert abs(tk / 2 - 1) < 0.05 and abs(s1 + 0.4) < 0.03 and abs(s2 + 1.6) < 0.03 and rms < 0.02


def cube(n=4, sigma=0.0):
    g = np.array([(x, y, z) for x in range(n) for y in range(n) for z in range(n)])
    idx = {tuple(p): k for k, p in enumerate(g)}
    I, J, R = [], [], []
    for k, p in enumerate(g):
        for d in np.eye(3, dtype=int):
            I.append(k), J.append(idx[tuple((p + d) % n)]), R.append(d * 8.0)
    return {"res": ["M"] * len(g), "pos": g * 8.0, "eps": np.zeros(len(g)), "i": np.array(I), "j": np.array(J),
            "r": np.array(R, float), "J2": np.full(len(I), 1e-4), "carrier": "hole", "z_periodic": True}, \
        [v for v in np.eye(3) * n * 8.0]


def test_film():
    net, box = cube()
    big, sb = SN.tile(net, box, (1, 1, 5))
    assert len(big["eps"]) == 320 and abs(sb[2][2] - 160) < 1e-9 and abs(sb[0][0] - 32) < 1e-9
    assert abs(FD.z_period(big) - 160) < 1e-9
    F = 1e5
    ss = K.steady_state_mobility(net, *K.edge_rates(net, 0.2, 0.05, 300.0, "marcus", field=(0, 0, F)), (0, 0, F))
    ordered = FD.tof_film(net, box, 0.0, 1.0, {"M": {"mean": 0.0, "sigma": 0.0}}, 150, [F], 0.2, 0.05, 300.0,
                          "marcus", seeds=1)["rows"][0]
    assert abs(ordered["mu_half"] / ss["mu_field"] - 1) < 0.1 and ordered["slopes"][0] > -0.3, ordered["slopes"]
    dis = FD.tof_film(net, box, 0.0, 1.0, {"M": {"mean": 0.0, "sigma": 0.13}}, 150, [F], 0.2, 0.05, 300.0, "marcus",
                      seeds=4)["rows"][0]
    assert dis["mu_half"] < 0.1 * ordered["mu_half"]
    assert dis["slopes"][0] < -0.35 and dis["slopes"][1] < dis["slopes"][0], dis["slopes"]     # dispersive, no plateau


if __name__ == "__main__":
    test_one_way_chain()
    test_tangent()
    test_film()
    print("test_tof_film ok")
