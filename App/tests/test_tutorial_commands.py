"""v2.27.0: every command line of the Chinese and English tutorials is accepted by the real parser, and both languages
contain the same commands."""
import argparse
import re
import shlex
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from mobility_tool.cli import build_parser  # noqa: E402

CALL = re.compile(r"MobilisCLI\.bat\s+(.*)")
ZH, EN = ROOT / "docs/tutorials", ROOT / "docs/tutorials_en"


def lines(path):
    """Complete command lines in the code blocks of a tutorial."""
    code = False
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("```"):
            code = not code
        elif code and (m := CALL.search(ln)):
            args = shlex.split(m[1].replace("\\", "/"))
            yield args[2:] if args[0] == "--lang" else args


def _error(self, message):
    raise ValueError(message)


def test_commands_parse(monkeypatch):
    monkeypatch.setattr(argparse.ArgumentParser, "error", _error)
    parser, bad, n = build_parser(), [], 0
    for path in sorted([*ZH.glob("*.md"), *EN.glob("*.md")]):
        for args in lines(path):
            n += 1
            try:
                parser.parse_args(args)
            except (ValueError, SystemExit) as e:
                bad.append(f"{path.parent.name}/{path.name}: {' '.join(args)[:90]} -> {e}")
    assert not bad, "\n".join(bad)
    assert n > 200


def test_same_commands_in_both_languages():
    en = {p.name[:2]: p for p in EN.glob("[01]*.md")}
    zh = {p.name[:2]: p for p in ZH.glob("[01]*.md")}
    assert set(en) == set(zh)
    for k in zh:
        a, b = [x[0] for x in lines(zh[k])], [x[0] for x in lines(en[k])]
        assert set(a) == set(b), (k, set(a) ^ set(b))
