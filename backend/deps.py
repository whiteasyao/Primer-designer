"""
担任：启动时检查必需包/CLI 是否安装；缺失时尝试 pip/mamba 自动安装。
"""
import yaml, json, subprocess, sys, os, shutil
from pathlib import Path
from packaging.version import parse as vparse
from importlib import metadata as md    # Python ≥3.8
from packaging.requirements import Requirement
from packaging.version import Version

YAML_PATH = Path(__file__).resolve().parents[1] / "env" / "environment.yml"

REQUIRED_PACKAGES = [
    'biopython>=1.79',  # For sequence handling
    'primer3-py',
    'pandas',
    'numpy',
    'requests>=2.25.0',  # For BLAST API requests in the specificity test module
    'loguru',
    'PyQt6',
    'tenacity',
    'diskcache',
    'snakemake'
]

# def load_required():
#     env = yaml.safe_load(YAML_PATH.read_text())
#     conda_req, pip_req = {}, {}
#     for dep in env["dependencies"]:
#         if isinstance(dep, str):                         # conda‑style
#             name, *ver = dep.split("=")
#             conda_req[name] = ver[0] if ver else None
#         elif isinstance(dep, dict) and "pip" in dep:
#             for pip_item in dep["pip"]:
#                 name, *ver = pip_item.split("==")        # pip 用 ==
#                 pip_req[name.lower()] = ver[0] if ver else None
#     return conda_req, pip_req

CONDA_BIN = os.path.join(sys.prefix, "bin")        # Unix
# Windows 兼容：CONDA_BIN = os.path.join(sys.prefix, "Scripts")

def has_cli() -> bool:
    """
    判断 CLI 是否可用：
    1) 在 PATH 里能找到
    2) 或 <env>/bin/tool 存在并可执行（确保环境未激活时也能查）
    """
    return shutil.which('mafft') is not None or \
           os.path.isfile(os.path.join(CONDA_BIN, 'mafft'))

def has_python_pkg(req_str: str) -> bool:
    req = Requirement(req_str)
    try:
        ver = Version(md.version(req.name))
    except md.PackageNotFoundError:
        return False
    return (not req.specifier) or (ver in req.specifier)

CONDA_BIN = os.path.join(sys.prefix, "bin")        # Unix

# def has_cli(tool: str) -> bool:
#     return shutil.which(tool) is not None or \
#         os.path.isfile(os.path.join(CONDA_BIN, tool))

# def compare(need, have):
#     missing, badver = [], []
#     for name, want in need.items():
#         if name not in have:
#             missing.append(name)
#         elif want and vparse(have[name]) < vparse(want):
#             badver.append((name, have[name], want))
#     return missing, badver

def check_requirements(reqs=REQUIRED_PACKAGES):
    missing = []
    # Python packages
    for r in reqs:
        if not has_python_pkg(r):
            missing.append(r)
    return missing

def auto_install(pkgs):
    if not pkgs:
        return True
    cmd = ["conda", "install", "-c", "bioconda"] + pkgs
    print("→ installing:", " ".join(pkgs))
    return subprocess.call(cmd) == 0

def pip_install(pkgs):          # pkgs is list["name==ver" | "name"]
    if not pkgs:
        return True
    cmd = [sys.executable, "-m", "pip", "install", "--no-cache-dir"] + pkgs
    print("→ pip install", " ".join(pkgs))
    return subprocess.call(cmd) == 0

def run():

    miss = check_requirements()
    mafft_exist = has_cli()
    installation_success = True
    if not miss and mafft_exist:
        print("✓ All dependencies satisfied")
        return True
    if miss:
        if not pip_install(miss):
             print("pip install failed")
             installation_success = False

    if not mafft_exist:
        if not auto_install('mafft'):
            print("mafft installation failed")
            installation_success = False

    return installation_success

if __name__ == "__main__":
    sys.exit(0 if run() else 1)
