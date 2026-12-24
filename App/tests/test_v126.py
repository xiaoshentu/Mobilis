# -*- coding: utf-8 -*-
"""v1.72.0: ipea --eom-ip / --eom-ea / --compare / --ref (correlated reference IP / EA and a table of several levels).

Independent checks on synthetic ORCA-style outputs: the roots of the last "EOM-CCSD RESULTS" block are read (an
earlier block is ignored), IP / EA kind from the method keyword, vertical IP = lowest root, EA = −root (attach) or
+root (affinity); swapped files are refused; deviations from a reference; CSV; CLI in English and Chinese."""
import csv
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
os.environ.setdefault("MOBILIS_LANG", "en")
from mobility_tool import ipea as IE  # noqa: E402

D = tempfile.mkdtemp()


def fake(name, kw, roots, early=None):
    txt = [f"|  1> ! {kw} cc-pVDZ", "|  2> %mdci nroots 3 end", ""]
    if early:
        txt += ["EOM-CCSD RESULTS (RHS)", ""] + [f"IROOT=  {i + 1}:  {w / 27.211386:.6f} au   {w:8.3f} eV   1.0 cm**-1"
                                                 for i, w in enumerate(early)] + ["", "(restart)"]
    txt += ["----------------------", "EOM-CCSD RESULTS (RHS)", "----------------------", ""]
    for i, w in enumerate(roots):
        txt += [f"IROOT=  {i + 1}:  {w / 27.211386:.6f} au   {w:8.3f} eV   {w * 8065.5:.1f} cm**-1",
                "  Amplitude    Excitation", "   0.95     7 -> x", ""]
    p = os.path.join(D, name)
    open(p, "w").write("\n".join(txt))
    return p


def test_reader():
    ip = fake("ip.out", "bt-PNO-IP-EOM-CCSD", [7.95, 7.12, 8.40], early=[9.0, 9.1])
    ea = fake("ea.out", "EA-EOM-CCSD", [-0.38, 0.85, 1.20])
    r = IE.read_eom(ip)
    assert r["kind"] == "IP" and r["roots_eV"] == [7.95, 7.12, 8.40] and "PNO-IP-EOM" in r["method"]
    e = IE.eom_ip_ea(ip, ea)
    assert abs(e["IP_v"] - 7.12) < 1e-12 and abs(e["EA_v"] - 0.38) < 1e-12
    e2 = IE.eom_ip_ea(None, fake("ea2.out", "EA-EOM-CCSD", [0.38, 0.12]), "affinity")
    assert abs(e2["EA_v"] - 0.38) < 1e-12
    for args in ((ea, None), (None, ip)):
        try:
            IE.eom_ip_ea(*args)
            raise AssertionError("swapped file accepted")
        except ValueError:
            pass
    try:
        IE.read_eom(fake("none.out", "IP-EOM-CCSD", []))
        raise AssertionError
    except ValueError:
        pass


def test_compare():
    rows = IE.compare_levels([("B3LYP", {"IP_v": 6.9, "EA_v": 0.6, "lambda_h": 0.1}), ("EOM", {"IP_v": 7.12})],
                             {"IP": 7.0, "EA": 0.5})
    assert abs(rows[0]["d_IP_v"] + 0.1) < 1e-12 and abs(rows[0]["d_EA_v"] - 0.1) < 1e-12
    assert "d_lambda_h" not in rows[0] and abs(rows[1]["d_IP_v"] - 0.12) < 1e-12
    out = os.path.join(D, "c.csv")
    IE.write_compare_csv(rows, out)
    got = list(csv.DictReader(open(out, encoding="utf-8")))
    assert got[1]["EA_v"] == "" and float(got[0]["d_IP_v"]) == -0.1


def test_cli():
    ip = fake("ip3.out", "IP-EOM-CCSD", [7.30, 7.95])
    ea = fake("ea3.out", "EA-EOM-CCSD", [-0.40])
    for lang in ("en", "zh"):
        out = os.path.join(D, f"cmp_{lang}.csv")
        p = subprocess.run([sys.executable, "-m", "mobility_tool", "ipea", "--eom-ip", ip, "--eom-ea", ea, "--ref",
                            "IP=7.2,EA=0.5", "--out", out], cwd=ROOT, capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "MOBILIS_LANG": lang, "PYTHONIOENCODING": "utf-8"}, timeout=300)
        assert p.returncode == 0, p.stderr
        assert "7.300" in p.stdout and "+0.100" in p.stdout and "-0.100" in p.stdout, p.stdout
        if lang == "zh":
            assert "垂直" in p.stdout, p.stdout
        assert os.path.exists(out)


def main():
    test_reader(); test_compare(); test_cli()
    print("test_v126 ok")


if __name__ == "__main__":
    main()
