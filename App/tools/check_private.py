"""Refuse a public package that contains unpublished molecule names or energies.

The names are stored as salted hashes, so this file does not reveal them. A new entry:
    python tools/check_private.py --hash NAME [NAME ...]      (prints the lines to add to HASHES)
A name is compared without case, hyphens and underscores; trailing digits are ignored, so one entry covers a series
(NAME1, NAME-2 ...). An entry that ends in a digit matches that member only. Zip and wheel files are searched as well."""
import hashlib
import io
import re
import sys
import zipfile
from pathlib import Path

SALT = "mobilis-public-check"
HASHES = {
    "0e03117ce9fac3ec2c6b",
    "11b78b8767b14c7c0342",
    "13af8703484ebae7cf10",
    "13cf263472e5a626a01c",
    "15f042d06b5bede2d24e",
    "1dd21089d8b55a6110d1",
    "241155e888672151caab",
    "2539ab1119ade79d75e9",
    "26db46a7f8ad2f437a0d",
    "28620533d85864970a8b",
    "307ff1987bd344aa0ea3",
    "3207feaa7a1b73bcc189",
    "336c1bd2264ae39a3ed8",
    "346c85847ec97469cd94",
    "3d045ee90d50ec8a6369",
    "467d1eb88e76d99cdf1f",
    "4996cc397eefe3c58af5",
    "512eea565b1e5101c713",
    "5a786a1057b78806504c",
    "5aaedfc79e2fcfb59b35",
    "5b2c6732b145246be13b",
    "654b17356ec11ba067e4",
    "66f142d3ccc6c61286a1",
    "68216af8d5c5e85c7c21",
    "709621f01e87229fc78d",
    "727b008c11b8813aabf5",
    "7703c664fef1960a25c2",
    "7933a0a345a2c834cac0",
    "7b0c07b8e465ec8e5dc2",
    "7e8358e41f8120f9f3c2",
    "826c78ece1a4ec9157af",
    "83d2cee51c15a684fa48",
    "841bff1e05a6447ab416",
    "879085bfb81ae34ceb24",
    "8c73c5f85e5f8c452445",
    "8c8c032f317a91d4b049",
    "8d91607064d93a631f23",
    "8f675a8892fa849cc079",
    "922af521cdb51228cbc6",
    "94ee128bcfbc3c482b84",
    "9a1a323dd3dedfc6f50b",
    "9b8afdb3c385c54cf0d4",
    "a22a7218972111f285f3",
    "a2f0a21ec6e2b6a6ea80",
    "a482dc59aed217794501",
    "ad8c57adbb425d15d934",
    "b1131e61cbdb716b4602",
    "b2fbe31170374437ba28",
    "b3bbcb13560f44446a2b",
    "b55ffb9c5beeb5dfd728",
    "c7f08b93255c85cd5436",
    "c9d204be820d2c1fc53c",
    "d346e7b82f85241c6a74",
    "db8c444d03ab291913d0",
    "dc072de439e891f0aae1",
    "e03a8b654d796bd92c8a",
    "e301c6c017f4103078e0",
    "eb5238df0399ce0b41d0",
    "eb77e3d123df4981bab5",
    "ee8f0a07f31f705e1f2d",
    "f238235a236724f817df",
    "f6e5784aee92887b8036",
}
SKIP = {".png", ".ico", ".pdf", ".npz", ".jpg", ".gif"}
TOKEN = re.compile(r"[A-Za-z][A-Za-z0-9]*(?:-[A-Za-z0-9]+)*|\d{2,5}\.\d{6,}")


def key(text):
    return hashlib.sha256((SALT + text).encode()).hexdigest()[:20]


def forms(token):
    """Spellings of one token that are looked up: the whole token, each run of hyphenated parts, with and without
    the trailing digits."""
    if token[0].isdigit():
        return {token}
    parts = token.upper().split("-")
    out = set()
    for i in range(len(parts)):
        for j in range(i + 1, min(len(parts), i + 3) + 1):
            s = "".join(parts[i:j])
            if len(s) <= 16:
                out |= {s, s.rstrip("0123456789")}
    return out


def hits(text, cache={}):
    found = set()
    for t in set(TOKEN.findall(text.replace("_", " "))):
        if t not in cache:
            cache[t] = any(key(f) in HASHES for f in forms(t))
        if cache[t]:
            found.add(t)
    return found


def scan_bytes(name, data):
    """[(file, number of hits)] of one file; archives are opened."""
    bad = [(name + " (file name)", 1)] if hits(name.replace("/", " ").replace(".", " ")) else []
    if data[:4] == b"PK\x03\x04":
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for n in z.namelist():
                bad += scan_bytes(name + "!" + n, z.read(n))
        return bad
    if Path(name).suffix.lower() in SKIP:
        return bad
    n = len(hits(data.decode("utf-8", errors="ignore")))
    return bad + ([(name, n)] if n else [])


def scan(root):
    root = Path(root)
    bad = []
    for p in sorted(root.rglob("*")):
        if p.is_file():
            bad += scan_bytes(p.relative_to(root).as_posix(), p.read_bytes())
    return bad


def check(root=None):
    """The report gives files and counts only, never the matched text."""
    bad = scan(root or Path(__file__).resolve().parents[2])
    if bad:
        raise SystemExit("Unpublished data found, no public package written:\n"
                         + "\n".join(f"  {n}: {k} hit(s)" for n, k in bad))
    return True


if __name__ == "__main__":
    if sys.argv[1:2] == ["--hash"]:
        for a in sys.argv[2:]:
            print(f'    "{key(re.sub(r"[-_ ]", "", a).upper())}",')
    else:
        check(sys.argv[1] if len(sys.argv) > 1 else None)
        print("No unpublished names or energies found")
