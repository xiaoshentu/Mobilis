# -*- coding: utf-8 -*-
"""Which tests exercise which modules: lets run_all.py run only the tests affected by a change.

The map is built from the source on every call (static analysis, about one second), so it never goes stale:
  1. module import graph of mobility_tool (``from . import x``, ``from .x import y``, also inside functions);
  2. command → modules: every ``sub.add_parser("name")`` with ``set_defaults(func=cmd_x)`` in cli*.py, plus the
     modules imported inside ``cmd_x``;
  3. test → modules: ``mobility_tool.x`` / ``from mobility_tool import x`` in the test, and every command name the
     test passes to ``python -m mobility_tool`` (any string literal equal to a command name);
  4. a change in module m affects every module that imports m at module level (transitively), modules that
     import it inside a function (one step) and every test that touches one of them; for cli*.py only the
     commands whose parser or function changed (when the old release is given with --since). A changed test file always runs itself. Over-selection is preferred to missing a test.

Command line:  python tests/testmap.py [--write tests/map.json] [--changed a.py,b.py] [--since OLD_DIR_OR_ZIP]
"""
import ast
import hashlib
import json
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PKG = ROOT / "mobility_tool"
CORE_SKIP = {"__init__", "__main__"}


def _parse(path):
    try:
        return ast.parse(path.read_text(encoding="utf-8"), str(path))
    except (SyntaxError, UnicodeDecodeError):
        return None


def _rel_imports(tree, modules):
    """Modules of the package imported anywhere in tree (relative or absolute)."""
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if node.level >= 1 or mod.startswith("mobility_tool"):
                base = mod.split(".")[-1] if mod and mod != "mobility_tool" else ""
                if base and base in modules:
                    out.add(base)
                elif not base:
                    out.update(a.name for a in node.names if a.name in modules)
        elif isinstance(node, ast.Import):
            for a in node.names:
                parts = a.name.split(".")
                if parts[0] == "mobility_tool" and len(parts) > 1 and parts[1] in modules:
                    out.add(parts[1])
        elif isinstance(node, ast.Attribute):
            if isinstance(node.value, ast.Name) and node.value.id == "mobility_tool" and node.attr in modules:
                out.add(node.attr)
    return out


def package_modules():
    return sorted(p.stem for p in PKG.glob("*.py"))


def import_graph(modules=None, lazy=False):
    """{module: imported modules}. lazy=False: module-level imports only; lazy=True: imports inside functions only."""
    modules = set(modules or package_modules())
    g = {}
    for m in modules:
        tree = _parse(PKG / f"{m}.py")
        if tree is None:
            g[m] = []
            continue
        top = _rel_imports(ast.Module(body=[n for n in tree.body if not isinstance(n, (ast.FunctionDef, ast.ClassDef))],
                                      type_ignores=[]), modules)
        deps = (_rel_imports(tree, modules) - top) if lazy else top
        g[m] = sorted(deps - {m})
    return g


def command_modules(modules=None):
    """{command: [modules]} from the parsers in cli*.py."""
    modules = set(modules or package_modules())
    out = {}
    for path in sorted(PKG.glob("cli*.py")):
        tree = _parse(path)
        if tree is None:
            continue
        funcs = {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
        for fn in ast.walk(tree):
            if not isinstance(fn, ast.FunctionDef):
                continue
            current = None
            # walk the statements in order so that set_defaults belongs to the last add_parser
            for node in _ordered_calls(fn):
                f = node.func
                if isinstance(f, ast.Attribute) and f.attr == "add_parser" and node.args \
                        and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                    current = node.args[0].value
                    out.setdefault(current, set()).add(path.stem)
                elif isinstance(f, ast.Attribute) and f.attr == "set_defaults" and current:
                    for kw in node.keywords:
                        if kw.arg == "func" and isinstance(kw.value, ast.Name) and kw.value.id in funcs:
                            out[current] |= _rel_imports(funcs[kw.value.id], modules)
    return {k: sorted(v) for k, v in out.items()}


def _ordered_calls(fn):
    calls = [n for n in ast.walk(fn) if isinstance(n, ast.Call)]
    return sorted(calls, key=lambda n: (n.lineno, n.col_offset))


def test_files():
    files = sorted(HERE.glob("test_*.py"))
    if (HERE / "smoke_gui.py").exists():
        files.append(HERE / "smoke_gui.py")
    return files


def test_modules(modules=None, commands=None):
    """{test file name: [modules]}."""
    modules = set(modules or package_modules())
    commands = commands if commands is not None else command_modules(modules)
    out = {}
    for f in test_files():
        tree = _parse(f)
        if tree is None:
            out[f.name] = sorted(modules)              # unreadable: assume it touches everything
            continue
        used = _rel_imports(tree, modules)
        if "mobility_tool" in f.read_text(encoding="utf-8"):
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, str) and node.value in commands:
                    used |= set(commands[node.value])
        out[f.name] = sorted(used)
    return out


def dependents(graph):
    """Reverse transitive closure: {m: modules that import m directly or indirectly, including m}."""
    rev = {m: set() for m in graph}
    for m, deps in graph.items():
        for d in deps:
            rev.setdefault(d, set()).add(m)
    out = {}
    for m in rev:
        seen, stack = {m}, [m]
        while stack:
            for n in rev.get(stack.pop(), ()):
                if n not in seen:
                    seen.add(n)
                    stack.append(n)
        out[m] = seen
    return out


def build():
    modules = package_modules()
    graph = import_graph(modules)
    lazy = import_graph(modules, lazy=True)
    commands = command_modules(modules)
    return {"modules": graph, "lazy": lazy, "commands": commands, "tests": test_modules(modules, commands)}


HUB_PREFIX = ("cli", "gui", "_cli_i18n", "_i18n", "i18n", "__main__", "__init__")


def is_hub(m):
    """Dispatchers and translation tables: imported by everything, so a change in a module they import must not
    select every test. A change in the hub itself is resolved per command (see hub_commands)."""
    return m.startswith(HUB_PREFIX)


def _command_blocks(tree, src):
    """{command: text of its parser block + its cmd function + helpers it calls} for one cli*.py source."""
    funcs = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    seg = {k: ast.get_source_segment(src, v) or "" for k, v in funcs.items()}
    out = {}
    for fn in funcs.values():
        current, start = None, None
        for node in _ordered_calls(fn):
            f = node.func
            if isinstance(f, ast.Attribute) and f.attr == "add_parser" and node.args \
                    and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                current, start = node.args[0].value, node.lineno
                out[current] = {"lines": [start, start], "func": None}
            elif current and isinstance(f, ast.Attribute) and f.attr == "set_defaults":
                out[current]["lines"][1] = node.end_lineno
                for kw in node.keywords:
                    if kw.arg == "func" and isinstance(kw.value, ast.Name):
                        out[current]["func"] = kw.value.id
    lines = src.splitlines()
    res = {}
    for cmd, d in out.items():
        a, b = d["lines"]
        text = "\n".join(lines[a - 1:b])
        fname = d["func"]
        if fname in funcs:
            text += seg[fname]
            called = {n.func.id for n in ast.walk(funcs[fname]) if isinstance(n, ast.Call)
                      and isinstance(n.func, ast.Name) and n.func.id in funcs}
            text += "".join(seg[c] for c in sorted(called))
        res[cmd] = text
    return res


def hub_commands(path, old_src=None):
    """Commands of a changed cli*.py whose parser, cmd function or called helpers changed. Without the old source:
    every command of the file."""
    src = Path(path).read_text(encoding="utf-8")
    new = _command_blocks(ast.parse(src), src)
    if old_src is None:
        return set(new)
    try:
        old = _command_blocks(ast.parse(old_src), old_src)
    except SyntaxError:
        return set(new)
    return {c for c, t in new.items() if old.get(c) != t}


def select(changed_paths, data=None, old_sources=None):
    """Tests to run for the changed files (paths relative to the source folder or absolute). old_sources:
    {"mobility_tool/cli.py": old text} lets a change in a cli*.py file select only the commands that changed."""
    data = data or build()
    old_sources = old_sources or {}
    dep = dependents(data["modules"])
    hit, tests, cmds = set(), set(), set()
    names = {Path(p).name for p in changed_paths}
    for p in changed_paths:
        p = Path(p)
        if p.parent.name == "tests" or p.name.startswith("test_"):
            if p.name in data["tests"]:
                tests.add(p.name)
            continue
        if p.suffix != ".py" or p.stem not in data["modules"]:
            continue
        if p.stem.startswith("cli"):
            cmds |= hub_commands(PKG / p.name, old_sources.get(f"mobility_tool/{p.name}"))
        elif is_hub(p.stem):
            hit.add(p.stem)
        else:
            # module-level importers propagate transitively; a lazy import (inside a function) adds the importing
            # module and its own module-level importers, one step
            first = dep.get(p.stem, {p.stem})
            lazy_users = {m for m, d in data.get("lazy", {}).items() if p.stem in d}
            for u in lazy_users:
                first = first | dep.get(u, {u})
            hit |= {m for m in first if not is_hub(m)}
    for t, mods in data["tests"].items():
        if hit & set(mods):
            tests.add(t)
    if cmds:
        for f in test_files():
            tree = _parse(f)
            if tree is None:
                continue
            lits = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)}
            if lits & cmds:
                tests.add(f.name)
    helpers = {n[:-3] for n in names if n.endswith(".py") and not n.startswith("test_") and n != "testmap.py"
               and (HERE / n).exists()}
    if helpers:
        for f in test_files():
            txt = f.read_text(encoding="utf-8")
            if any(f"import {h}" in txt or f"from {h} " in txt for h in helpers):
                tests.add(f.name)
    return sorted(tests)


def old_sources_from(old):
    """{relative path: text} of the cli*.py files of an older release (folder or zip)."""
    old = Path(old)
    out = {}
    if old.is_file() and zipfile.is_zipfile(old):
        with zipfile.ZipFile(old) as z:
            for n in z.namelist():
                parts = Path(n).parts
                if "mobility_tool" in parts and Path(n).name.startswith("cli") and n.endswith(".py"):
                    out[f"mobility_tool/{Path(n).name}"] = z.read(n).decode("utf-8")
    else:
        for p in (old / "mobility_tool").glob("cli*.py"):
            out[f"mobility_tool/{p.name}"] = p.read_text(encoding="utf-8")
    return out


def _hashes_dir(root):
    root = Path(root)
    if root.is_file() and zipfile.is_zipfile(root):
        out = {}
        with zipfile.ZipFile(root) as z:
            for n in z.namelist():
                parts = Path(n).parts
                for key in ("mobility_tool", "tests"):
                    if key in parts and n.endswith(".py"):
                        rel = "/".join(parts[parts.index(key):])
                        out[rel] = hashlib.sha1(z.read(n)).hexdigest()
        return out
    out = {}
    for key in ("mobility_tool", "tests"):
        for p in (root / key).glob("*.py"):
            out[f"{key}/{p.name}"] = hashlib.sha1(p.read_bytes()).hexdigest()
    return out


def changed_since(old):
    """Files of mobility_tool/ and tests/ that differ from an older release (folder or zip)."""
    a, b = _hashes_dir(old), _hashes_dir(ROOT)
    return sorted(k for k in b if a.get(k) != b[k])


def main(argv):
    data = build()
    if "--write" in argv:
        out = Path(argv[argv.index("--write") + 1])
        out.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
        print(f"wrote {out}")
    changed = []
    if "--changed" in argv:
        changed += [c for c in argv[argv.index("--changed") + 1].replace(",", " ").split() if c]
    if "--since" in argv:
        changed += changed_since(argv[argv.index("--since") + 1])
    old = old_sources_from(argv[argv.index("--since") + 1]) if "--since" in argv else None
    if changed:
        print("changed:", " ".join(changed))
        for t in select(changed, data, old):
            print(t)
    elif "--write" not in argv:
        print(f"{len(data['modules'])} modules, {len(data['commands'])} commands, {len(data['tests'])} tests")


if __name__ == "__main__":
    main(sys.argv[1:])
