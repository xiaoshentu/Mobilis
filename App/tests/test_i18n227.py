"""v2.27.0: the HTML reports and the bilingual messages of the workbench follow the interface language."""
import contextlib
import io
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mobility_tool import audit_batch, cli_periodic, design_report, i18n, size_scan  # noqa: E402
from mobility_tool.cli import main  # noqa: E402
from tools.film_design_demo import make  # noqa: E402

HAN = re.compile("[一-鿿]")
CIF = ROOT / "tests/data/anthracene_COD5000168.cif"


def text(path):
    return Path(path).read_text(encoding="utf8")


class Reports(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.tmp = Path(d.name)
        for p in (patch.dict(os.environ, MOBILIS_RESULTS=str(self.tmp / "records")), patch.object(i18n, "GUI", False)):
            p.start()
            self.addCleanup(p.stop)

    def pages(self, lang):
        out = self.tmp / lang
        out.mkdir()
        with patch.object(i18n, "CLI_LANG", lang), contextlib.redirect_stdout(io.StringIO()):
            yield "audit", audit_batch.save(audit_batch.batch(CIF), out / "audit")
            yield "periodic", cli_periodic.export(cli_periodic.run(CIF, "hole", size=[3, 3, 3], n_real=1), out / "periodic")
            for name, sizes in (("sizes", [3, 4, 5, 6]), ("size", [3])):
                yield name, size_scan.scan(CIF, out, "hole", sizes, [1, 2], n_real=1)[0]
            yield "design", design_report.run(make(out), out)[0]
            d = ROOT / "examples/teaching"
            yield "summary", design_report.run(d / "contrast.csv", out, True, d / "statistics.csv")[0]

    def test_reports(self):
        for name, path in self.pages("en"):
            page = text(path)
            left = [x for x in re.findall(r"[^<>\n]*[一-鿿][^<>\n]*", page)]
            self.assertEqual(left, [], name)
            self.assertIn('lang="en"', page)
        for name, path in self.pages("zh"):
            page = text(path)
            self.assertIn('lang="zh"', page)
            self.assertTrue(HAN.search(page), name)

    def test_sampling_page(self):
        levels = self.tmp / "levels.csv"
        levels.write_text("res,mol,frame,eHOMO_EHT_eV\n" + "".join(
            f"M,{i},{j},{-5 - (i * 7 % 11) / 100 - j / 200}\n" for i in range(12) for j in range(3)), encoding="utf8")
        sample = self.tmp / "sample.csv"
        sample.write_text("res,mol,frame\n" + "".join(f"M,{i},{j}\n" for i in range(4) for j in range(3)), encoding="utf8")
        with patch.dict(os.environ, MOBILIS_LANG="en"), contextlib.redirect_stdout(io.StringIO()):
            main(["sampling-audit", str(levels), str(sample), "--draws", "200"])
        page = next(self.tmp.glob("records/**/report.html"))
        self.assertIsNone(HAN.search(text(page)))

    def test_names_unchanged(self):
        """A crystal named in Chinese keeps its name in the data of the English report."""
        cif = self.tmp / "全网电子.cif"
        cif.write_bytes(CIF.read_bytes())
        with patch.object(i18n, "CLI_LANG", "en"):
            page = cli_periodic.export(cli_periodic.run(cif, "hole", size=[3, 3, 3], n_real=1), self.tmp / "p")
        self.assertIn("全网电子", text(page))

    def test_whole_words(self):
        """A short English fragment is not replaced inside a longer word."""
        i18n.CLI_LANG = "zh"
        for s in ("intermediate regime", "a remediation"):
            self.assertNotRegex(i18n.tr_cli_zh(s), "[A-Za-z][\u4e00-\u9fff]+[A-Za-z]")

    def test_one(self):
        from mobility_tool import workbench  # noqa: F401
        for lang, want in (("en", "Workers adjusted 8 → 4"), ("zh", "并行上限调整 8 → 4")):
            with patch.object(i18n, "LANG", lang):
                self.assertEqual(i18n.one("Workers adjusted / 并行上限调整 8 → 4"), want)
        with patch.object(i18n, "LANG", "en"):
            self.assertEqual(i18n.one("参数来源未填写 / Parameter sources missing"), "Parameter sources missing")
        with patch.object(i18n, "LANG", "zh"):
            self.assertEqual(i18n.one("参数来源未填写 / Parameter sources missing"), "参数来源未填写")


if __name__ == "__main__":
    unittest.main()
