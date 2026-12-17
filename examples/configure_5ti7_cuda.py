"""Create CUDA variants of the three verified 5TI7 example configurations."""
import argparse
from pathlib import Path

import yaml


def configure(case: Path):
    pending = {}
    for name in ("predict", "pacsq-smoke", "fm-smd-smoke"):
        source = case / f"{name}.yaml"
        config = yaml.safe_load(source.read_bytes())
        if name == "predict":
            config["device"] = "cuda"
        elif name == "pacsq-smoke":
            config["selection"]["device"] = "cuda"
            config["engine"]["platform"] = {
                "name": "CUDA", "precision": "mixed", "deterministic_forces": True,
            }
        else:
            config["guidance"]["device"] = "cuda"
            config["simulation"]["platform"] = "CUDA"
            config["simulation"].pop("threads", None)

        target = case / f"{name}-cuda.yaml"
        content = yaml.safe_dump(config, sort_keys=False).encode("utf-8")
        if target.exists():
            if target.read_bytes() != content:
                raise ValueError(f"{target} differs. Move it aside before retrying.")
        else:
            pending[target] = content

    # Check all three paths before creating any files. Never replace an existing file.
    for target, content in pending.items():
        with target.open("xb") as output:
            output.write(content)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="Directory prepared by prepare_5ti7.py")
    args = parser.parse_args()
    try:
        configure(args.case)
    except (OSError, KeyError, TypeError, ValueError, yaml.YAMLError) as exc:
        parser.error(str(exc))
    print(f"CUDA configurations ready in {args.case}")
