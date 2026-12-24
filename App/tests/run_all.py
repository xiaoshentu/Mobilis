"""依次运行 tests/ 下的测试脚本 (不需要 Gaussian / ADF)。

用法: python tests/run_all.py [--quick] [--ioenc gbk]
      [--changed a.py,b.py]        只运行受这些文件影响的测试 (模块 → 测试的映射见 tests/testmap.py)
      [--since 旧版本文件夹或 zip]   与旧版本比较，只运行受改动影响的测试
      [--only test_x.py,test_y.py]  只运行列出的测试
      [--list]                      只列出将要运行的测试，不运行"""
import os
import subprocess
import sys
import time
from pathlib import Path

# child processes: UTF-8 output and English messages unless a test asks for Chinese (Windows, GUI language)
os.environ["PYTHONIOENCODING"] = "utf-8"  # _WINENV
os.environ.setdefault("MOBILIS_LANG", "en")

HERE = Path(__file__).resolve().parent
SLOW = {"smoke_gui.py", "test_v18.py", "test_v32.py"}


def main():
    quick = "--quick" in sys.argv
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(errors="replace")       # 中文 Windows 控制台 (GBK)
    # --ioenc gbk: 让子进程按中文 Windows 控制台的编码输出，用于在 Linux / CI 上发现编码问题
    ioenc = sys.argv[sys.argv.index("--ioenc") + 1] if "--ioenc" in sys.argv else "utf-8"
    env = dict(os.environ, PYTHONIOENCODING=ioenc)
    env.setdefault("MOBILIS_LANG", "en")               # 不受图形界面保存的语言影响
    env.pop("PYTHONUTF8", None)
    files = sorted(p for p in HERE.glob("test_*.py"))
    files.append(HERE / "smoke_gui.py")
    files = _selected(files)
    if "--list" in sys.argv:
        for f in files:
            print(f.name)
        return
    bad = []
    root = HERE.parent
    keep = {"__pycache__", ".pytest_cache", "build", "mobilis.egg-info"}   # 打包测试的中间文件，结束时删除
    sys.path.insert(0,str(root/'mobility_tool'))
    from result_archive import Run
    run=Run('regression')
    print("Archive:", run.path)
    before = {p.name for p in root.iterdir()}
    for f in files:
        if quick and f.name in SLOW:
            continue
        t0 = time.time()
        args=['--full'] if '--full' in sys.argv and f.name=='test_periodic_layer.py' else []
        env['MOBILIS_TEST_SCRIPT']=f.name
        r = subprocess.run([sys.executable, str(f)]+args, cwd=HERE.parent, capture_output=True, text=True, encoding=ioenc, errors="replace", env=env)
        ok = r.returncode == 0
        print(f"{'ok  ' if ok else 'FAIL'} {f.name:24s} {time.time() - t0:6.1f} s", flush=True)
        if not ok:
            bad.append(f.name)
            print((r.stdout + r.stderr)[-3000:])
        stray = sorted({p.name for p in root.iterdir()} - before - keep)
        run.record(f,r,time.time()-t0,stray)
        if stray:                                       # 测试不得在软件文件夹里留下结果文件
            print(f"FAIL {f.name}: 在软件文件夹中留下了 {', '.join(stray)}")
            bad.append(f.name)
    run.meta['full']='--full' in sys.argv
    run.finish('failed' if bad else ('passed' if run.meta['tests'] else 'empty'))
    print("没有匹配的测试" if not run.meta["tests"] else ("全部通过" if not bad else f"失败: {', '.join(bad)}"))
    sys.exit(1 if bad else 0)


def _arg(name):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else None


def _selected(files):
    """Apply --only / --changed / --since. Without them: all files."""
    only, changed, since = _arg("--only"), _arg("--changed"), _arg("--since")
    if only:
        want = {Path(x).name for x in only.replace(",", " ").split()}
        return [f for f in files if f.name in want]
    if not (changed or since):
        return files
    sys.path.insert(0, str(HERE))
    import testmap
    paths = [c for c in (changed or "").replace(",", " ").split() if c]
    old = None
    if since:
        paths += testmap.changed_since(since)
        old = testmap.old_sources_from(since)
    pick = set(testmap.select(paths, old_sources=old))
    print(f"改动文件 / changed: {' '.join(paths) or '-'}")
    print(f"受影响的测试 / selected: {len(pick)} of {len(files)}", flush=True)
    return [f for f in files if f.name in pick]


if __name__ == "__main__":
    main()
