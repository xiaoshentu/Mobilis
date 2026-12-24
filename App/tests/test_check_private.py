"""v2.27.0: a public package with an unpublished molecule name is refused (names stored as hashes; invented name here)."""
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools import check_private as C  # noqa: E402


def test_refuses_names(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(C, "HASHES", {C.key("QXZBA"), C.key("QXB4"), C.key("1234.567891234")})
    (tmp_path / "ok.md").write_text("QXB3 and QXB44 and 1234.567891235 are not listed, QXZB neither", encoding="utf-8")
    assert C.scan(tmp_path) == [] and C.check(tmp_path)
    for text in ("QXZBA", "qxzba7", "jobs/QXZBA1_02_S1.log", "QX-ZBA", "D-QX-B4", "E = -1234.567891234 Eh"):
        (tmp_path / "bad.md").write_text(text, encoding="utf-8")
        assert C.scan(tmp_path) == [("bad.md", 1)], text
        with pytest.raises(SystemExit) as e:
            C.check(tmp_path)
        assert "QX" not in str(e.value).upper() and "bad.md" in str(e.value)
    (tmp_path / "bad.md").unlink()
    with zipfile.ZipFile(tmp_path / "a.whl", "w") as z:
        z.writestr("pkg/QXZBA2.py", "x = 1")
        z.writestr("pkg/b.py", "# QXB4")
    assert [n for n, _ in C.scan(tmp_path)] == ["a.whl!pkg/QXZBA2.py (file name)", "a.whl!pkg/b.py"]
