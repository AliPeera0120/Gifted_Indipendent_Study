"""
Regenerate every figure and results file for the project, in order.

Run:  python scripts/make_all_figures.py
"""
import json
import os

import _bootstrap  # noqa: F401  (sets up sys.path + dirs)
import mp1_initial_simulations as mp1
import mp2_treatment_and_parameters as mp2
import mp3_sensitivity_and_comparison as mp3
from _bootstrap import RESDIR


def main():
    print("=== MP1 ===");  mp1.main()
    print("=== MP2 ===");  mp2.main()
    print("=== MP3 ===");  mp3.main()

    # Merge per-MP results into a single results.json for the write-ups.
    merged = {}
    for tag in ("mp1", "mp2", "mp3"):
        p = os.path.join(RESDIR, f"{tag}.json")
        if os.path.exists(p):
            with open(p) as fh:
                merged[tag] = json.load(fh)
    with open(os.path.join(RESDIR, "results.json"), "w") as fh:
        json.dump(merged, fh, indent=2)
    print("\nAll figures + merged results/results.json written.")


if __name__ == "__main__":
    main()
