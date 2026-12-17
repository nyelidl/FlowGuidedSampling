"""Offline distribution checks. Run via python -m unittest discover -s tests."""
import base64
import csv
from email.parser import Parser
import hashlib
import importlib.util
import io
from pathlib import Path
import tempfile
import tomllib
import unittest
from unittest.mock import patch
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location("test_module", ROOT / name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


installer = load("install.py")
case = load("examples/prepare_5ti7.py")
replay = load("examples/replay/replay.py")


class Distribution(unittest.TestCase):
    def test_profiles(self):
        for machine, os_name, cuda, file in [
            ("x86_64", "Linux", False, "linux-cpu"), ("x86_64", "Linux", True, "linux-cuda"),
            ("arm64", "Darwin", False, "macos-cpu"),
        ]:
            self.assertEqual(installer.profile(os_name, machine, cuda), file)
            self.assertIn("-r ../requirements.txt", (ROOT / "requirements" / (file + ".txt")).read_text())
        with self.assertRaises(ValueError):
            installer.profile("Darwin", "arm64", True)

    def test_wheels_match_sources(self):
        installer.verify_wheels()
        for name in ("fm-guidance", "pacs-q", "fm-smd"):
            root = ROOT / "packages" / name / "src"
            paths = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.suffix in (".py", ".in")}
            wheel, = (ROOT / "wheels").glob(name.replace("-", "_") + "-*.whl")
            with ZipFile(wheel) as z:
                self.assertEqual({f for f in z.namelist() if ".dist-info/" not in f}, paths)
                for f in paths:
                    self.assertEqual(z.read(f), (root / f).read_bytes(), f)

    def test_bundle_metadata(self):
        project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
        packages = {}
        for wheel in (ROOT / "wheels").glob("*.whl"):
            with ZipFile(wheel) as archive:
                path, = (p for p in archive.namelist() if p.endswith(".dist-info/METADATA"))
                meta = Parser().parsestr(archive.read(path).decode("utf-8"))
            stem = meta["Name"].lower().replace("-", "_")
            self.assertEqual(wheel.name, f"{stem}-{meta['Version']}-py3-none-any.whl")
            packages[meta["Name"]] = meta
        suite = packages.pop(project["name"])
        self.assertEqual(suite["Version"], project["version"])
        self.assertEqual(suite["Requires-Python"], project["requires-python"])
        self.assertEqual(suite.get_payload().strip(), project["readme"]["text"].strip())
        self.assertCountEqual(suite.get_all("Requires-Dist"), project["dependencies"])
        for dependency in project["dependencies"]:
            spec, version = dependency.split("==")
            name, _, extra = spec.partition("[")
            package = packages.pop(name)
            self.assertEqual(package["Version"], version, name)
            if extra:
                self.assertIn(extra.rstrip("]"), package.get_all("Provides-Extra", []), name)
        self.assertFalse(packages)

    def test_release_tag(self):
        version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
        self.assertEqual(case.RELEASE, "v" + version.replace("b", "-beta."))
        self.assertIn(f'version: "{case.RELEASE[1:]}"', (ROOT / "CITATION.cff").read_text())
        self.assertIn(f"/releases/tag/{case.RELEASE})", (ROOT / "README.md").read_text())

    def test_wheel_licenses(self):
        for wheel in (ROOT / "wheels").glob("*.whl"):
            with self.subTest(wheel=wheel.name), ZipFile(wheel) as archive:
                path, = (p for p in archive.namelist() if p.endswith(".dist-info/METADATA"))
                meta = Parser().parsestr(archive.read(path).decode("utf-8"))
                component = meta["Name"].lower()
                source = ROOT if component == "flowguidedsampling" else ROOT / "packages" / component
                project = tomllib.loads((source / "pyproject.toml").read_text())["project"]
                self.assertEqual(meta["License-Expression"], project["license"])
                files = {p.relative_to(source).as_posix()
                         for pattern in project["license-files"] for p in source.glob(pattern)}
                self.assertIn("LICENSE", files)
                if source != ROOT:
                    self.assertIn("THIRD_PARTY_NOTICES.md", files)
                self.assertCountEqual(meta.get_all("License-File"), files)
                for name in files:
                    member = path.removesuffix("METADATA") + "licenses/" + name
                    self.assertEqual(archive.read(member), (source / name).read_bytes())

    def test_5ti7_published_hashes(self):
        guide = (ROOT / "docs/5ti7.md").read_text()
        model = ROOT / "packages/fm-guidance"
        checkpoint = case.EXPECTED["inputs/epoch_0400.pt"]
        self.assertIn(case.ARCHIVE_SHA256, guide)
        self.assertIn(checkpoint, guide)
        self.assertIn(checkpoint, (model / "checkpoints/README.md").read_text())
        self.assertIn("sha256: " + checkpoint, (model / "models/MODEL_MANIFEST.yaml").read_text())

    def test_wheel_records(self):
        for wheel in (ROOT / "wheels").glob("*.whl"):
            with self.subTest(wheel=wheel.name), ZipFile(wheel) as archive:
                record, = (p for p in archive.namelist() if p.endswith(".dist-info/RECORD"))
                rows = list(csv.reader(io.StringIO(archive.read(record).decode("utf-8"))))
                self.assertCountEqual([row[0] for row in rows], archive.namelist())
                for path, digest, size in rows:
                    if path == record:
                        self.assertEqual((digest, size), ("", ""))
                        continue
                    data = archive.read(path)
                    encoded = base64.urlsafe_b64encode(hashlib.sha256(data).digest())
                    self.assertEqual(digest, "sha256=" + encoded.decode("ascii").rstrip("="), path)
                    self.assertEqual(size, str(len(data)), path)

    def test_cuda_matrix(self):
        for driver, gpu, expected in [
            ((12, 6), (8, 9), "12.6"), ((12, 7), (9, 0), "12.6"),
            ((12, 8), (12, 0), "12.8"), ((12, 9), (8, 6), "12.8"),
            ((13, 0), (7, 5), "13.0"), ((13, 2), (12, 0), "13.0"),
            ((13, 0), (7, 0), "12.6"),
        ]:
            with self.subTest(driver=driver, gpu=gpu):
                self.assertEqual(installer.select_cuda(driver, gpu), expected)
        self.assertEqual(installer.select_cuda((13, 0), (8, 9), "12.6"), "12.6")
        for driver, gpu, pin in [
            ((12, 4), (8, 9), "auto"), ((12, 6), (12, 0), "auto"),
            ((12, 6), (8, 9), "13.0"), ((13, 0), (7, 0), "12.8"),
        ]:
            with self.assertRaisesRegex(ValueError, "No compatible"):
                installer.select_cuda(driver, gpu, pin)

    def test_cuda_profiles_match(self):
        for version, name in installer.CUDA_PROFILES.items():
            lines = (ROOT / "requirements" / (name + ".txt")).read_text().splitlines()
            tag = "cu" + version.replace(".", "")
            for requirement in (
                "-r ../requirements.txt", f"torch==2.11.0+{tag}",
                f"torch-scatter==2.1.2+pt211{tag}", f"torch-cluster==1.6.3+pt211{tag}",
                f"--extra-index-url https://download.pytorch.org/whl/{tag}",
                f"--find-links https://data.pyg.org/whl/torch-2.11.0+{tag}.html",
                f"openmm[cuda{version.split('.')[0]}]==8.6.1",
            ):
                self.assertIn(requirement, lines)

    def test_cuda_unavailable(self):
        with patch("ctypes.CDLL", side_effect=OSError("unavailable")):
            with self.assertRaisesRegex(ValueError, "libcuda"):
                installer.cuda_hardware()
        with patch("ctypes.CDLL") as lib:
            lib.return_value.cuInit.return_value = 100
            with self.assertRaisesRegex(ValueError, "CUDA_VISIBLE_DEVICES"):
                installer.cuda_hardware()

    def test_cuda_driver_query(self):
        def write(ptr, value):
            ptr._obj.value = value
            return 0
        with patch("ctypes.CDLL") as lib:
            cuda = lib.return_value
            cuda.cuInit.return_value = 0
            cuda.cuDeviceGet.return_value = 0
            cuda.cuDriverGetVersion.side_effect = lambda ptr: write(ptr, 12060)
            cuda.cuDeviceGetAttribute.side_effect = lambda ptr, attr, dev: write(ptr, {75: 8, 76: 9}[attr])
            self.assertEqual(installer.cuda_hardware(), ((12, 6), (8, 9)))

    def test_existing_cuda(self):
        with tempfile.TemporaryDirectory() as tmp:
            env = Path(tmp)
            self.assertIsNone(installer.existing_cuda(env))
            (env / "pyvenv.cfg").touch()
            (env / "lib/python3.13/site-packages/torch-2.11.0+cu126.dist-info").mkdir(parents=True)
            self.assertEqual(installer.existing_cuda(env), "12.6")

    def test_cuda_example_is_separate(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            env = root / ".venv-cuda"
            (env / "bin").mkdir(parents=True)
            (env / "bin/python").touch()
            (env / "pyvenv.cfg").touch()
            with (patch.object(installer, "ROOT", root),
                  patch("sys.stdout", new_callable=io.StringIO),
                  patch.object(installer, "profile", return_value="linux-cuda"),
                  patch.object(installer, "cuda_hardware", return_value=((12, 6), (8, 9))),
                  patch.object(installer.subprocess, "run") as run,
                  patch("sys.argv", ["install.py", "--cuda", "--example"])):
                installer.main()
            calls = [[str(arg) for arg in c.args[0]] for c in run.call_args_list]
            self.assertIn("requirements/linux-cu126.txt", calls[0])
            self.assertEqual(calls[2][-2:], ["--cuda", "12.6"])
            self.assertEqual(calls[3][-1], str(root / "runs/5ti7-cuda"))
            self.assertTrue(calls[4][1].endswith("configure_5ti7_cuda.py"))
            self.assertEqual(calls[5][-1], "predict-cuda.yaml")

    def test_github_download_uses_release_filename(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "run"
            def download(args, check):
                self.assertTrue(check)
                self.assertEqual(args[args.index("--pattern") + 1], case.ASSET)
                folder = Path(args[args.index("--dir") + 1])
                (folder / case.ASSET).write_bytes(b"case")

            def stage(archive, target):
                self.assertEqual(archive.read_bytes(), b"case")
                target.mkdir()

            with (patch.object(case.shutil, "which", return_value="/usr/bin/gh"),
                  patch.object(case.subprocess, "run", side_effect=download),
                  patch.object(case, "stage", side_effect=stage)):
                case.prepare(None, output)
            self.assertTrue(output.is_dir())

    def test_corrupt_archive_cannot_replace_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            bad = work / "test.zip"
            bad.write_bytes(b"incomplete")
            output = work / "run"
            with self.assertRaises(ValueError):
                case.prepare(bad, output)
            self.assertFalse(output.exists())
            output.mkdir()
            existing = output / "results"
            existing.write_text("keep")
            with self.assertRaises(ValueError):
                case.prepare(bad, output)
            self.assertEqual(existing.read_text(), "keep")

    def test_local_archive_and_reuse(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            test = load("examples/prepare_5ti7.py")
            test.EXPECTED = {"inputs/file": hashlib.sha256(b"test").hexdigest()}
            archive = work / test.ASSET
            with ZipFile(archive, "w") as z:
                z.writestr(archive.stem + "/inputs/file", b"test")
                z.writestr("../other", b"ignored")
            test.ARCHIVE_SHA256 = test.digest(archive)
            test.prepare(archive, work / "run")
            test.prepare(None, work / "run")
            self.assertEqual((work / "run/inputs/file").read_bytes(), b"test")
            self.assertFalse((work / "other").exists())

    def test_recorded_example(self):
        runs = replay.read_runs()
        self.assertEqual(len(runs), 5)
        self.assertEqual([round(s[39], 2) for s in runs[1]], [2.41, 2.16, 6.91, 0.66])
        rmsd = runs[1][3]
        self.assertEqual(rmsd.index(min(rmsd)) + 1, 91)
        self.assertEqual(round(min(rmsd), 2), 0.39)
        self.assertEqual(round(rmsd[-1], 2), 1.30)

    def test_recorded_chart(self):
        runs = replay.read_runs()
        svg = replay.chart(1, runs[1], 40)
        self.assertEqual(svg, replay.DATA.with_suffix(".svg").read_text(encoding="utf-8"))
        drawing = ElementTree.fromstring(svg)
        self.assertEqual(len(drawing.findall(".//{*}polyline")), 4)
        self.assertEqual(len(drawing.findall(".//{*}circle")), 4)


if __name__ == "__main__":
    unittest.main()
