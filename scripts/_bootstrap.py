"""Shared path/setup helper for the analysis scripts."""
import os
import sys
import json

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(REPO_ROOT, "src")
FIGDIR = os.path.join(REPO_ROOT, "figures")
RESDIR = os.path.join(REPO_ROOT, "results")

if SRC not in sys.path:
    sys.path.insert(0, SRC)

os.makedirs(FIGDIR, exist_ok=True)
os.makedirs(RESDIR, exist_ok=True)


def fig(name):
    """Absolute path for a figure file inside figures/."""
    return os.path.join(FIGDIR, name)


def dump_results(tag, obj):
    """Write a results JSON for a marking period."""
    path = os.path.join(RESDIR, f"{tag}.json")
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=2, default=float)
    return path
