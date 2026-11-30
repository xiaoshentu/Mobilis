"""依次运行 tests/ 下的全部测试脚本 (不需要 Gaussian / ADF)。用法: python tests/run_all.py [--quick] [--ioenc gbk]"""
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
    bad = []
    root = HERE.parent
    keep = {"__pycache__", ".pytest_cache", "build", "mobilis.egg-info"}   # 打包测试的中间文件，结束时删除
    before = {p.name for p in root.iterdir()}
    for f in files:
        if quick and f.name in SLOW:
            continue
        t0 = time.time()
        r = subprocess.run([sys.executable, str(f)], cwd=HERE.parent, capture_output=True, text=True, encoding=ioenc, errors="replace", env=env)
        ok = r.returncode == 0
        print(f"{'ok  ' if ok else 'FAIL'} {f.name:24s} {time.time() - t0:6.1f} s", flush=True)
        if not ok:
            bad.append(f.name)
            print((r.stdout + r.stderr)[-3000:])
        stray = sorted({p.name for p in root.iterdir()} - before - keep)
        if stray:                                       # 测试不得在软件文件夹里留下结果文件
            print(f"FAIL {f.name}: 在软件文件夹中留下了 {', '.join(stray)}")
            bad.append(f.name)
            import shutil
            for n in stray:
                q = root / n
                shutil.rmtree(q, ignore_errors=True) if q.is_dir() else q.unlink(missing_ok=True)
    import shutil
    for n in keep - before:
        shutil.rmtree(root / n, ignore_errors=True)
    print("全部通过" if not bad else f"失败: {', '.join(bad)}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
