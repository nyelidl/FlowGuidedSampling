"""Shared schema primitives for validation and configuration tools."""
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import yaml

REQUIRED = object()


@dataclass(frozen=True)
class Field:
    kind: type | tuple
    description: str
    default: object = REQUIRED
    unit: str = ""
    choices: tuple = ()
    lower: float | None = None
    path: bool = False
    advanced: bool = False

    def parse(self, value, name, base):
        if value is None and self.default is None:
            return None
        if not isinstance(value, self.kind) or (isinstance(value, bool) and self.kind is not bool):
            raise ValueError(f"{name}: invalid type {type(value).__name__}")
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            if not isfinite(value) or (self.lower is not None and value < self.lower):
                raise ValueError(f"{name}: must be finite and >= {self.lower}")
        if self.choices and value not in self.choices:
            raise ValueError(f"{name}: choose one of {self.choices}")
        if self.path:
            value = (base / value).resolve()
            if not value.is_file():
                raise ValueError(f"{name}: file does not exist: {value}")
            return str(value)
        return value


def resolve(schema, given, section, base):
    if not isinstance(given, dict):
        raise ValueError(f"{section}: expected a mapping")
    if unknown := given.keys() - schema.keys():
        raise ValueError(f"{section}: unknown keys {sorted(unknown)}")
    result = {}
    for name, field in schema.items():
        value = given.get(name, field.default)
        if value is REQUIRED:
            raise ValueError(f"{section}.{name}: required")
        result[name] = field.parse(value, f"{section}.{name}", base)
    return result


def read_yaml(path):
    class UniqueLoader(yaml.SafeLoader):
        def construct_mapping(self, node, deep=False):
            keys = [self.construct_object(key, deep=deep) for key, _ in node.value]
            if len(keys) != len(set(keys)):
                raise ValueError("Duplicate YAML mapping key")
            return super().construct_mapping(node, deep)
    with Path(path).open(encoding="utf-8") as stream:
        return yaml.load(stream, Loader=UniqueLoader)


NUMBER = (int, float)
SELECTION = (str, list)
