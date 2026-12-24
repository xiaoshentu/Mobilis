"""v2.25.1: ORCA reading and the GROMACS options are part of the interface and of the command reference."""
import argparse
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLBACKEND", "Agg")

OPTIONS = (("film-run", "--gmx"), ("film-run", "--mdrun-args"), ("bulk-run", "--gmx"), ("bulk-run", "--mdrun-args"),
           ("cg-backmap", "--gmx"), ("cg-lj", "--gmx"), ("dep-scan", "--gmx"), ("phosphor", "--orca-soc"),
           ("film-workflow", "--python"))


def main():
    from mobility_tool import gui_domains as GD, i18n
    from mobility_tool.gui import CommandTab
    from mobility_tool.public_text import OTHER, caption
    old = i18n.LANG
    try:
        for lang in ("zh", "en"):
            i18n.set_lang(lang)
            forms = CommandTab._subparsers()
            for cmd in ("orca-read", "orca-soc"):
                p, desc = forms[cmd]
                assert "ORCA" in desc and "ORCA" in i18n.tr(GD.LABELS[cmd]), (lang, cmd, desc)
                assert GD.domain_of_command(cmd).key == "optics"
            for cmd, flag in OPTIONS:
                a = next(x for x in forms[cmd][0]._actions if flag in x.option_strings)
                assert a.help != argparse.SUPPRESS and len(a.help) > 5, (lang, cmd, flag, a.help)
                if flag == "--gmx":
                    assert a.default == "gmx" and "GROMACS" in a.help, (lang, cmd, a.help)
            for cmd in ("tadf-snap", "ht-gen"):
                a = next(x for x in forms[cmd][0]._actions if x.dest == "program")
                assert set(a.choices) == {"orca", "gaussian"}, (cmd, a.choices)
            assert not OTHER.search(caption("traj: LAMMPS dump or GROMACS .gro", "traj"))
            assert "GROMACS" in caption("traj: LAMMPS dump or GROMACS .gro", "traj")
        ref = (ROOT / "docs" / "COMMANDS_zh.md").read_text(encoding="utf-8")
        for cmd, flag in OPTIONS + (("orca-read", "--out"), ("orca-soc", "--map")):
            block = ref.split(f'<a id="cmd-{cmd}"></a>', 1)[1].split('<a id="cmd-', 1)[0]
            assert f"`{flag}`" in block, (cmd, flag)
    finally:
        i18n.set_lang(old)

    # the windows open, and what is typed reaches the command line
    from mobility_tool import gui
    import tempfile
    tmp = Path(tempfile.mkdtemp())
    gui.CONFIG = tmp / "config.json"
    gui.CONFIG.write_text('{"overview_seen": true}', encoding="utf-8")
    app = gui.App()
    app.sync = True
    try:
        for cmd in ("orca-read", "orca-soc"):
            assert app.open_command(cmd).cmd.get() == cmd
        d = app.open_command("film-run")
        var = {f: v for a, k, v, f in d.widgets}
        next(v for a, k, v, f in d.widgets if a.dest == "dir").set(str(tmp))
        var["--gmx"].set("/opt/gmx/bin/gmx")
        argv = d.argv()
        assert argv[argv.index("--gmx") + 1] == "/opt/gmx/bin/gmx", argv
        d = app.open_command("tadf-snap")
        assert next(v for a, k, v, f in d.widgets if f == "--program").get() == "orca"
    finally:
        app.destroy()
    print("test_fix2251 ok")


if __name__ == "__main__":
    main()
