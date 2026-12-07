"""YAML config loading with ${ENV_VAR} and ~ expansion for the ``paths`` section only.

Expansion is limited to ``paths`` because other values legitimately contain ``~`` or ``$``:
a model formula such as ``~donor + condition`` would otherwise be rewritten by
``os.path.expanduser`` into a home-directory path.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import yaml


def _expand(value: Any) -> Any:
    if isinstance(value, str):
        return os.path.expanduser(os.path.expandvars(value))
    if isinstance(value, dict):
        return {k: _expand(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_expand(v) for v in value]
    return value


def load_config(path: str | Path) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh) or {}
    if "paths" in cfg:
        cfg["paths"] = _expand(cfg["paths"])
    return cfg
