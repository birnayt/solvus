"""Portability regression tests for C++20 core headers (IWYU <cstddef> / std::size_t)."""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.filterwarnings("error")

HEADERS = (
    "math_utils.hpp",
    "models.hpp",
    "haplotype_realign.hpp",
    "ploidy_hmm.hpp",
)


def _find_cpp20_compilers(tmp_path: Path) -> list[str]:
    candidates: list[str] = []
    env_cxx = os.environ.get("CXX")
    if env_cxx:
        p = shutil.which(env_cxx)
        if p:
            candidates.append(p)
    for name in ("g++", "clang++", "c++"):
        p = shutil.which(name)
        if p and p not in candidates:
            candidates.append(p)
    probe = tmp_path / "_cpp20_probe.cpp"
    probe.write_text("#include <cstddef>\nstd::size_t x = 0;\n", encoding="utf-8")
    usable: list[str] = []
    for cxx in candidates:
        res = subprocess.run(
            [cxx, "-std=c++20", "-fsyntax-only", str(probe)],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if res.returncode == 0:
            usable.append(cxx)
    return usable


@pytest.mark.parametrize("hdr", HEADERS)
def test_standalone_headers_qualify_size_t(hdr: str):
    repo_root = Path(__file__).resolve().parents[1]
    hdr_path = repo_root / "src" / "solvus_core" / hdr
    if not hdr_path.is_file():
        pytest.skip("C++ source tree not present (installed wheel)")
    src = hdr_path.read_text(encoding="utf-8")
    # Strip // line comments before scanning so prose mentions do not false-trigger
    code_lines = [re.sub(r"//.*", "", ln) for ln in src.splitlines()]
    bad = [
        (i, ln.strip())
        for i, ln in enumerate(code_lines, 1)
        if re.search(r"(?<!std::)(?<!::)\bsize_t\b", ln)
    ]
    assert not bad, f"Unqualified size_t in {hdr}: {bad}"


@pytest.mark.parametrize("hdr", HEADERS)
def test_core_headers_compile_standalone_cpp20(tmp_path: Path, hdr: str):
    repo_root = Path(__file__).resolve().parents[1]
    src_dir = repo_root / "src"
    if not (src_dir / "solvus_core" / hdr).is_file():
        pytest.skip("C++ source tree not present (installed wheel)")

    compilers = _find_cpp20_compilers(tmp_path)
    if not compilers:
        pytest.skip("No C++20 compiler available on PATH")

    tu = tmp_path / f"check_{hdr}.cpp"
    tu.write_text(f'#include "solvus_core/{hdr}"\n', encoding="utf-8")
    for cxx in compilers:
        res = subprocess.run(
            [cxx, "-std=c++20", "-fsyntax-only", f"-I{src_dir}", str(tu)],
            capture_output=True,
            text=True,
            timeout=60,
        )
        assert res.returncode == 0, (
            f"{cxx} failed to parse solvus_core/{hdr} standalone:\n{res.stderr}"
        )
