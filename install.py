"""Install the local FlowGuidedSampling wheels in a dedicated environment."""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
import venv

ROOT = Path(__file__).resolve().parent
DEFAULT_ENV = ROOT / ".venv"
# Ordered newest first. Use the intersection of the Torch and PyG wheel sets.
CUDA_PROFILES = {"13.0": "linux-cuda", "12.8": "linux-cu128", "12.6": "linux-cu126"}


def cuda_hardware():
    """Read the driver's CUDA API level and the first visible GPU, without Torch or nvcc."""
    import ctypes as ct

    def check(result):
        if result:
            raise ValueError(f"CUDA driver error {result}. Check nvidia-smi and CUDA_VISIBLE_DEVICES "
                             "or omit --cuda for a CPU install.")

    try:
        driver = ct.CDLL("libcuda.so.1")
        check(driver.cuInit(0))
        version, device, major, minor = (ct.c_int() for _ in range(4))
        check(driver.cuDriverGetVersion(ct.byref(version)))
        check(driver.cuDeviceGet(ct.byref(device), 0))
        # CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR and _MINOR
        check(driver.cuDeviceGetAttribute(ct.byref(major), 75, device))
        check(driver.cuDeviceGetAttribute(ct.byref(minor), 76, device))
    except (OSError, AttributeError) as exc:
        raise ValueError("Cannot load the NVIDIA driver. Expose the GPU and libcuda.so.1 "
                         f"or omit --cuda for a CPU install. ({exc})") from exc
    return (version.value // 1000, version.value % 1000 // 10), (major.value, minor.value)


def select_cuda(driver, capability, requested="auto"):
    """Require native driver support, including for OpenMM's runtime-compiled kernels."""
    for version in CUDA_PROFILES:
        if requested not in ("auto", version) or tuple(map(int, version.split("."))) > driver:
            continue
        # PyTorch 2.11: older architectures need cu126, Blackwell needs cu128+.
        if version == "12.6" and (5, 0) <= capability < (10, 0):
            return version
        if version != "12.6" and capability >= (7, 5):
            return version
    hint = ("Try --cuda without a version or omit it for CPU." if requested != "auto" else
            "The available builds start at CUDA 12.6. Omit --cuda for CPU.")
    raise ValueError(f"No compatible CUDA build ({requested}) for driver CUDA "
                     f"{driver[0]}.{driver[1]} and compute capability {capability[0]}.{capability[1]}. "
                     f"{hint}")


def existing_cuda(target):
    """Keep the same compatible wheel set across driver upgrades and repeated checks."""
    if not (target / "pyvenv.cfg").is_file():
        return None
    packages = target / "lib"
    for version in CUDA_PROFILES:
        tag = "cu" + version.replace(".", "")
        if any(packages.glob(f"python*/site-packages/torch-*+{tag}.dist-info")):
            return version
    return None


def verify_wheels(root=ROOT):
    hashes = {}
    for line in (root / "wheels/SHA256SUMS").read_text().splitlines():
        checksum, name = line.split()
        hashes[name] = checksum
    expected = {line[2:] for line in (root / "requirements.txt").read_text().splitlines()
                if line.startswith("./wheels/")}
    if len(expected) != 4 or expected != hashes.keys():
        raise ValueError("Wheel list disagrees with wheels/SHA256SUMS.")
    for name, checksum in hashes.items():
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Checksum mismatch for {name}. Restore this file before installing.")


def profile(system, machine, cuda):
    if system == "Linux" and machine == "x86_64":
        return "linux-cuda" if cuda else "linux-cpu"
    if system == "Darwin" and machine == "arm64" and not cuda:
        return "macos-cpu"
    raise ValueError("Use x86-64 Linux for CPU or NVIDIA CUDA, or Apple Silicon for CPU. "
                     "See docs/installation.md for other POSIX environments.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cuda", nargs="?", const="auto", choices=["auto", *CUDA_PROFILES],
                     help="Linux NVIDIA GPU. Automatically select a supported CUDA build or pin one.")
    cli.add_argument("--venv", type=Path, help="Environment directory (default: .venv or .venv-cuda)")
    cli.add_argument("--check", action="store_true", help="Check an existing environment without installing")
    cli.add_argument("--verify-only", action="store_true", help="Only check local wheel hashes, offline")
    cli.add_argument("--example", nargs="?", const="", metavar="ZIP",
                     help="Prepare 5TI7 and run inference, downloading with gh unless a local ZIP is given")
    args = cli.parse_args()
    if args.verify_only and args.example is not None:
        cli.error("--verify-only does not stage examples.")
    verify_wheels()
    print("Verified all four local wheels.", flush=True)
    if args.verify_only:
        return
    if sys.version_info < (3, 11):
        cli.error("Use Python 3.13 on Linux or Python 3.12 on Apple Silicon.")
    target = (args.venv or (ROOT / ".venv-cuda" if args.cuda else DEFAULT_ENV)).expanduser().absolute()
    python = target / "bin/python"
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.setdefault("PIP_DEFAULT_TIMEOUT", "120")
    if args.cuda or not args.check:
        name = profile(platform.system(), platform.machine(), bool(args.cuda))
    checks = [python, ROOT / "examples/check_install.py"]
    if args.cuda:
        driver, capability = cuda_hardware()
        previous = existing_cuda(target)
        requested = previous if previous and args.cuda == "auto" else args.cuda
        version = select_cuda(driver, capability, requested)
        if previous and previous != version:
            cli.error(f"{target} already uses CUDA {previous}. Select a fresh directory with --venv.")
        name = CUDA_PROFILES[version]
        print(f"Driver CUDA {driver[0]}.{driver[1]}, GPU capability {capability[0]}.{capability[1]}. "
              f"Selected CUDA {version} for PyTorch, PyG and OpenMM.", flush=True)
        checks.extend(["--cuda", version])
    if not args.check:
        print(f"Installing {name} into {target}", flush=True)
        if not (target / "pyvenv.cfg").is_file():
            if target.exists() and (not target.is_dir() or any(target.iterdir())):
                cli.error(f"{target} is not an empty directory or a Python virtual environment.")
            venv.create(target, with_pip=True)
        if not python.is_file():
            cli.error(f"Missing {python}. Choose a new directory with --venv.")
        # Use the active Command Line Tools SDK symlink for the ParmEd C++ build.
        sdk = Path("/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk")
        if name == "macos-cpu" and sdk.is_dir() and not env.get("DEVELOPER_DIR"):
            env.setdefault("SDKROOT", str(sdk))
        subprocess.run([python, "-m", "pip", "install", "-r", f"requirements/{name}.txt"],
                       cwd=ROOT, check=True, env=env)
    if not (target / "pyvenv.cfg").is_file() or not python.is_file():
        cli.error(f"No environment at {target}. Run the installer without --check first.")
    subprocess.run([python, "-m", "pip", "check"], cwd=ROOT, env=env, check=True)
    subprocess.run(checks, cwd=ROOT, env=env, check=True)
    if args.example is not None:
        case = ROOT / "runs" / ("5ti7-cuda" if args.cuda else "5ti7")
        command = [python, ROOT / "examples/prepare_5ti7.py", "--output", case]
        if args.example:
            command.append(Path(args.example).expanduser().absolute())
        subprocess.run(command, cwd=ROOT, env=env, check=True)
        if args.cuda:
            subprocess.run([python, ROOT / "examples/configure_5ti7_cuda.py", case],
                           cwd=ROOT, env=env, check=True)
        config = "predict-cuda.yaml" if args.cuda else "predict.yaml"
        field = case / "results/prediction.npz"
        if not field.exists():
            subprocess.run([target / "bin/fm-guidance", "predict", "--config", config],
                           cwd=case, env=env, check=True)
        else:
            print(f"Checking existing prediction at {field}", flush=True)
        subprocess.run([python, ROOT / "examples/check_5ti7.py", case], check=True, env=env)
    activate = target / "bin/activate"
    print(f"Ready. Activate with: source {shlex.quote(os.path.relpath(activate) if activate.is_relative_to(Path.cwd()) else str(activate))}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        sys.exit(str(exc))
    except subprocess.CalledProcessError as exc:
        sys.exit(f"Command failed ({exc.returncode}). See docs/installation.md for recovery steps.")
