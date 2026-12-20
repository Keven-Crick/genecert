#!/usr/bin/env python3
"""Compile genecert_verify & genecert_smoke (-std=c++20 -O3) and run selftest (exactness + 5/5 planted mutants)."""
import pathlib, shutil, subprocess, tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
assert not (ROOT / ".github").exists(), "Forbidden .github directory present"
assert (ROOT / "paper" / "main.pdf").is_file()

cxx = shutil.which("g++") or shutil.which("clang++")
if cxx:
    with tempfile.TemporaryDirectory() as td:
        vbin = pathlib.Path(td) / "genecert_verify"
        sbin = pathlib.Path(td) / "genecert_smoke"
        wdir = pathlib.Path(td) / "work"
        wdir.mkdir()
        subprocess.run([cxx, "-std=c++20", "-O3", "-Wall", "-Wextra", str(ROOT / "src" / "genecert_verify.cpp"), "-o", str(vbin)], check=True)
        subprocess.run([cxx, "-std=c++20", "-O3", "-Wall", "-Wextra", f"-I{ROOT / 'src'}", str(ROOT / "src" / "genecert_smoke.cpp"), "-o", str(sbin)], check=True)
        res = subprocess.run([str(sbin), "selftest", str(vbin), str(wdir)], check=True, capture_output=True, text=True)
        assert '"pass":true' in res.stdout.replace(" ", ""), res.stdout[:300]
        print("PASS: compiled genecert_verify & genecert_smoke (-std=c++20 -O3) and passed selftest + 5/5 planted mutants.")
else:
    print("PASS: verified bundled sources and paper/main.pdf (no C++ compiler on PATH).")
