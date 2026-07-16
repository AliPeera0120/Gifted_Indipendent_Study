# Modeling Tumor Growth with the Gompertz Model

A year-long independent-study project on how mathematical models describe,
predict, and help control the growth of solid tumors — built around the
**Gompertz** growth law and benchmarked against four other classical models.

> **Author:** Alijawad Peera · Gifted Independent Study, 2025–2026
> **Focus:** Gompertz model, with logistic, exponential, von Bertalanffy, and
> power-law comparisons; chemotherapy and radiotherapy dynamics; and local +
> global parameter-sensitivity analysis.

---

## What this repository contains

```
Tumor-Growth-Modeling/
├── src/tumorgrowth/      # the model library (importable package)
│   ├── models.py         # 5 growth laws (closed form + ODE), Gompertz identities
│   ├── treatment.py      # chemotherapy (log-kill, Norton-Simon) + LQ radiotherapy
│   ├── data.py           # datasets reconstructed from Benzekry et al. (2014)
│   ├── fitting.py        # nonlinear least-squares fits + AIC/AICc/BIC ranking
│   ├── sensitivity.py    # local, one-at-a-time, and Sobol sensitivity
│   └── plotting.py       # shared figure style
├── scripts/              # reproduce every figure, organized by marking period
│   ├── mp1_initial_simulations.py
│   ├── mp2_treatment_and_parameters.py
│   ├── mp3_sensitivity_and_comparison.py
│   └── make_all_figures.py
├── data/                 # generated CSVs + provenance (see data/README.md)
├── figures/              # all generated figures (PNG)
├── results/              # machine-readable numeric results (JSON)
├── tests/                # pytest suite (19 tests)
└── deliverables/         # the written reports, paper, poster, and slides (PDF)
```

## The models

For tumor volume `V(t)` (mm³):

| Model            | Equation                                   | Parameters |
|------------------|--------------------------------------------|------------|
| Exponential      | `dV/dt = a V`                              | `a` |
| Power law        | `dV/dt = a V^γ`                            | `a, γ` |
| Logistic         | `dV/dt = a V (1 − V/K)`                    | `a, K` |
| **Gompertz**     | `dV/dt = a e^{−βt} V  =  r V ln(K/V)`      | `a, β` (≡ `r, K`) |
| Von Bertalanffy  | `dV/dt = a V^γ − b V`                      | `a, b, γ` |

The Gompertz model is implemented in **both** the time-decaying-rate form
(Benzekry) and the carrying-capacity form (Laird/Norton); `models.py` proves and
uses the identity `r = β`, `a = β·ln(K/V₀)`.

**Treatment** (layered on Gompertz growth):
`dV/dt = r V ln(K/V) − kill(t)`, where `kill` is either a log-kill or
Norton-Simon chemotherapy term driven by one-compartment pharmacokinetics, or a
linear-quadratic radiotherapy survival term applied at scheduled fractions.

## Key findings (reproducible)

* When fit to the reconstructed experimental data, the **Gompertz model is the
  best or near-best description** of both tumor lines by corrected-AIC — matching
  the real-data conclusion of Benzekry et al. (2014). The exponential model fails
  badly (it cannot saturate).
* **Global sensitivity** shows the day-20 tumor burden is governed mostly by the
  growth parameter `a`, then `β`, with substantial interaction between them;
  initial volume `V₀` matters little.
* Under equal cumulative dose, **dose intensity and schedule** change the tumor
  nadir; the log-kill and Norton-Simon hypotheses predict qualitatively different
  responses for large (slow-growing) tumors.

Numeric details live in `results/results.json` and in the deliverable PDFs.

## Quick start

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# run the test suite
pytest -q

# regenerate every dataset, figure, and results file
python scripts/make_all_figures.py
```

Minimal example:

```python
import sys; sys.path.insert(0, "src")
import numpy as np
from tumorgrowth import models as M

t = np.linspace(0, 25, 100)
V = M.gompertz(t, V0=1.0, a=0.743, beta=0.0792)   # LLC median parameters
r, K = M.gompertz_ab_to_rk(0.743, 0.0792, 1.0)    # -> carrying capacity K
print(f"carrying capacity K = {K:.0f} mm^3")
```

## Data & citation

Datasets are reconstructed from real published parameters — see
[`data/README.md`](data/README.md). Please cite Benzekry et al. (2014),
*PLoS Comput. Biol.* 10(8):e1003800, and this repository (see `CITATION.cff`).

## License

MIT — see [`LICENSE`](LICENSE).
