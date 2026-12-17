"""Exercise the installed packages in a temporary directory, offline."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BIN = Path(sys.executable).parent


def run(command, *args):
    result = subprocess.run([BIN / command, *args], text=True, stdout=subprocess.PIPE, check=True)
    return result.stdout


def check_cuda(expected):
    try:
        import torch

        if torch.version.cuda != expected:
            found = torch.version.cuda or "CPU only"
            sys.exit(f"Expected PyTorch CUDA {expected}, found {found}. "
                     "Reinstall with --cuda in a fresh environment.")
        if not torch.cuda.is_available():
            sys.exit("PyTorch cannot access CUDA. Check nvidia-smi and CUDA_VISIBLE_DEVICES.")
        import torch_cluster
        import torch_scatter

        points = torch.arange(12, device="cuda", dtype=torch.float32).reshape(4, 3)
        groups = torch.tensor([0, 0, 1, 1], device="cuda")
        maxima, _ = torch_scatter.scatter_max(points, groups, dim=0)
        torch.testing.assert_close(maxima, points[1::2])
        edges = torch_cluster.radius_graph(points, r=6.0)
        if not edges.is_cuda or edges.shape != (2, 6):
            raise RuntimeError("Expected six directed edges on the GPU.")
        torch.cuda.synchronize()
        print(f"PyG CUDA      {expected} on {torch.cuda.get_device_name()} passed", flush=True)
    except Exception as error:
        sys.exit(f"PyTorch/PyG CUDA test failed ({error}). Check the driver and use matching "
                 "CUDA builds of torch, torch-cluster and torch-scatter.")

    try:
        import openmm

        platform = openmm.Platform.getPlatformByName("CUDA")
        system = openmm.System()
        system.addParticle(12.0)
        integrator = openmm.VerletIntegrator(0.001)
        context = openmm.Context(system, integrator, platform, {"Precision": "mixed"})
        context.setPositions([[0., 0., 0.]])
        integrator.step(2)
        gpu = platform.getPropertyValue(context, "DeviceName")
        print(f"OpenMM CUDA   Mixed-precision integration on {gpu} passed", flush=True)
    except Exception as error:
        sys.exit(f"OpenMM CUDA test failed ({error}). Check the driver and install "
                 f"openmm[cuda{expected.split('.')[0]}] in this environment.")


def check_field():
    import torch
    import torch_cluster  # Load native extensions, which must match the Torch build.
    import torch_scatter
    from fm_guidance.jacobian import atomic_velocity, forcefm_jacobian

    points = torch.tensor([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    jac = forcefm_jacobian(points, [], [])
    shift = torch.tensor([1., 0., 0.])
    field = atomic_velocity(jac, shift, torch.zeros(3), torch.empty(0))
    torch.testing.assert_close(field, shift.expand_as(points))
    print("FM-Guidance   Cartesian translation check passed (no checkpoint)", flush=True)


def check_pacs():
    source = ROOT / "packages/pacs-q/examples"
    with tempfile.TemporaryDirectory(prefix="flow-pacs-") as folder:
        cfg = Path(folder) / "distance.yaml"
        shutil.copyfile(source / cfg.name, cfg)
        shutil.copytree(source / "demo_inputs", cfg.parent / "demo_inputs")
        run("pacs_q_tool", "check", cfg)
        run("pacs_q_md", "--config", cfg)
        status = json.loads(run("pacs_q_tool", "status", "--run-dir", cfg.parent / "results_distance"))
        if status["completed_cycles"] != 2:
            raise RuntimeError(f"Unexpected PaCS-Q status: {status}")
    print("PaCS-Q        Completed two distance-guided OpenMM cycles", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuda", metavar="VERSION", help="Test PyG and OpenMM on CUDA (e.g. 12.6)")
    args = parser.parse_args()
    if not __debug__:
        sys.exit("Run without -O so all numerical assertions are enabled.")
    for name, expected in (("FlowGuidedSampling", "1.0.0b1"), ("FM-Guidance", "1.0.0rc1"),
                           ("PaCS-Q", "2.0.0"), ("FM-SMD", "0.1.0")):
        if version(name) != expected:
            sys.exit(f"Expected {name} {expected}, found {version(name)}")
    if args.cuda is not None:
        check_cuda(args.cuda)
    for command in ("fm-guidance", "fm-smd", "pacs_q_fm", "pacs_q"):
        run(command, "--help")
    check_field()
    check_pacs()
    subprocess.run([sys.executable, ROOT / "packages/fm-smd/tests/test_bias.py"], check=True)
    print("FM-SMD        Projection force, work and restart checks passed", flush=True)


if __name__ == "__main__":
    main()
