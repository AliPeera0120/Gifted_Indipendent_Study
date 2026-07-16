# Modeling Tumor Growth — Complete Walkthrough & Mentor Study Guide

*A from-scratch explanation of the whole project: what it is, why it matters, what every piece means, and how to talk about it. Written assuming no prior background.*

---

## 0. The 30-second version (your elevator pitch)

> "Tumors grow in a very regular, predictable shape — fast at first, then slowing down as they get big. My project asks how well simple math equations can capture that shape. I built a Python toolkit that implements five classic growth equations, fit them to real published tumor data, added chemotherapy and radiation, and analyzed which factors matter most. The Gompertz equation came out as the best simple description of tumor growth, and I documented exactly where it works and where it fails."

Everything below is the long version of that paragraph.

---

## 1. What this project actually is

### The big question
Cancer is uncontrolled cell growth. But "uncontrolled" doesn't mean "random." When scientists measure a tumor's size day after day and plot it, they get a smooth, repeatable curve: the tumor grows quickly when it's small, then slows down and levels off as it gets large. This happens across many tumor types, animals, and labs.

That regularity is the whole opportunity. If growth follows a predictable pattern, we can write a **mathematical model** — an equation — that reproduces the pattern. My project investigates how to build such a model, focusing on one famous equation called the **Gompertz model**.

### Why it matters
A good growth model does three things:
1. **Compresses** messy biology into a few meaningful numbers.
2. Lets us ask **"what if"** questions (what if the tumor grew 20% faster? what if we treated on day 20 instead of day 30?).
3. Supports **forecasting** and **rational treatment design** — the long-term payoff for medicine.

### What "modeling" means here
A model is just an equation (or set of equations) that takes a starting point and predicts what happens over time. Our models predict **tumor volume** (how big the tumor is, in cubic millimeters, mm³) as a function of **time** (in days).

---

## 2. The biology you need (and it's not much)

A tumor starts as a tiny clump of cells that divide rapidly. While it's smaller than about a millimeter, every cell is close to a blood vessel, so oxygen and nutrients are plentiful and the tumor grows **exponentially** (a fixed *percentage* increase per day — like compound interest).

This can't last. As the tumor enlarges, three things slow it down:
- **Diffusion limits:** the center is now too far from blood vessels, so it becomes starved of oxygen (hypoxic) and can die (necrotic). Only an outer shell keeps dividing.
- **Crowding / pressure:** cells physically squeezed together divide less.
- **Blood supply lags:** the tumor must grow its own vessels (angiogenesis), and that supply never quite keeps up.

**The one fact that drives everything:** the tumor's *specific growth rate* — its growth speed **per unit of size** — starts high and steadily falls as the tumor grows. Every model in this project is a different guess about *how* that slowdown happens.

---

## 3. The math, explained from scratch

### What is a differential equation?
Don't be scared of the notation. `dV/dt` just means **"the rate at which volume V is changing right now."** If `dV/dt` is big, the tumor is growing fast at this instant; if it's small, growth has slowed.

A growth model is a rule for `dV/dt` — it says how fast the tumor grows *depending on how big it currently is*. Solving the equation (which the computer does) turns that instantaneous rule into a full curve of size-vs-time.

### The five models, in plain English
Each has a "growth rule" and a personality:

| Model | Growth rule (`dV/dt =`) | Plain-English personality |
|---|---|---|
| **Exponential** | `a·V` | "Grow by a fixed percentage forever." Never slows. Only realistic when the tumor is tiny. |
| **Power law** | `a·V^γ` | "Grow, but with the rate tied to something like surface area, not full volume." Slows gently. |
| **Logistic** | `a·V·(1 − V/K)` | "Grow toward a ceiling K, slowing symmetrically." Slows too *late* to match real tumors. |
| **Gompertz** | `r·V·ln(K/V)` | "Grow toward a ceiling K, but slow down *early*." Matches real tumors best. ⭐ |
| **Von Bertalanffy** | `a·V^γ − b·V` | "Build-up minus break-down." Flexible; has an extra knob. |

Here `a`, `r`, `b` are growth-rate numbers; `K` is the **carrying capacity** (the maximum size the tumor levels off at); `γ` (gamma) is an exponent that controls the shape.

### The star: the Gompertz model
This is the centerpiece, so understand it well. It can be written two ways that look different but are **the exact same curve**:

**Form 1 (biological):**  `dV/dt = r·V·ln(K/V)`
Read it as: growth speed = (a rate `r`) × (current size `V`) × (how far you still are from the ceiling, measured as `ln(K/V)`). When the tumor is tiny, `ln(K/V)` is large → fast growth. As `V` approaches the ceiling `K`, `ln(K/V)` → 0 → growth stops.

**Form 2 (time-based, used by the paper we cite):**  `dV/dt = a·e^(−βt)·V`
Read it as: it grows exponentially, but the growth rate itself **decays over time** at rate `β` (beta). Early on the rate is `a`; later it fades away.

**The solved curve:**  `V(t) = V₀ · exp[ (a/β)·(1 − e^(−βt)) ]`, and the ceiling is `K = V₀ · e^(a/β)`.

**Why two forms matter (a good thing to show a mentor):** I proved they're identical, with the simple translation `r = β` and `a = β·ln(K/V₀)`. So `β` is literally the classic growth rate, and `a` is the tumor's *initial* growth speed. I even wrote an automated test that checks the two forms produce the same numbers.

**The three parameters (knobs):**
- `a` = how fast it grows initially.
- `β` = how quickly that growth *slows down*.
- `K` = the plateau size (determined by `a` and `β` together).

**The Gompertz "signature":** if you plot specific growth rate against `ln(V)`, you get a straight, downward line. That straight line is the fingerprint scientists use to check "is this tumor growing Gompertz-style?"

**One neat detail:** Gompertz grows fastest when the tumor is at about **37% of its final size** (`K/e`), whereas the logistic model grows fastest at 50%. Real tumors hit peak speed early — which is exactly why Gompertz fits better than logistic.

---

## 4. The data — and an honest point you should be ready to explain

Good modeling needs real data. I used two real experimental tumor lines from a landmark 2014 open-access paper (Benzekry et al., *PLoS Computational Biology*):
- **Lewis lung carcinoma (LLC):** a mouse lung tumor.
- **LM2-4 breast:** a human breast tumor grown in mice.

**The honest nuance (mentors may ask):** that paper published its per-animal measurements as *graphs*, not as a downloadable table, and the raw numbers aren't freely available in machine-readable form. So I *reconstructed* realistic datasets using the paper's **real published numbers**: its best-fit Gompertz parameters, its reported animal-to-animal variability, and its reported measurement-error model. Then I simulated individual "animals" from those real parameters and added realistic measurement noise.

**Why that's legitimate:** every number anchoring the simulation is a real published estimate, it's fully documented (`data/README.md`), and it's a standard practice when raw data can't be redistributed. And I built the pipeline so that if you ever *do* get real raw data, you just drop it in and everything works unchanged. Be upfront about this — it shows integrity, and it's defensible.

---

## 5. What I actually did — quarter by quarter

The project follows the four marking periods from my proposal.

### Marking Period 1 — Research & Foundations
**Goal:** understand the biology and math, and build + test the simulation tools.
**What I did:** researched tumor biology and the history of these models (Gompertz's 1825 mortality law → Laird applying it to tumors in 1964 → modern use). Implemented all five models in Python. Wrote a test suite that confirms each equation behaves correctly (e.g., each saturating model really does level off at its predicted ceiling; the two Gompertz forms match).
**Deliverable:** `MP1_Research_Foundations.pdf` — the literature review, the Gompertz derivation, and the first validated simulations.

### Marking Period 2 — Simulations & Treatment
**Goal:** make the simulations richer and add treatment.
**What I did:** studied how the two Gompertz knobs (`a`, `β`) reshape the tumor. Then added two therapies:
- **Chemotherapy** — modeled the drug concentration in the body over time and subtracted a "cell-kill" term. I compared two classic theories: **log-kill** (a drug kills a fixed *fraction* of cells regardless of tumor size) and **Norton–Simon** (kill is tied to how fast the tumor is growing, so big slow tumors are harder to kill).
- **Radiation** — used the standard **linear-quadratic** model, where each radiation dose multiplies the surviving tumor by a survival fraction, with regrowth in between.
**Deliverable:** `MP2_Findings_Journal.pdf` — a dated lab-notebook of experiments and observations.

### Marking Period 3 — Sensitivity Analysis & Model Comparison
**Goal:** turn observations into rigorous, quantitative claims.
**What I did:** three things — (1) **fit** every model to the data and **ranked** them fairly; (2) ran a full **sensitivity analysis** to find which parameters matter; (3) wrote an honest **strengths/weaknesses** assessment of Gompertz. This doubles as the draft of the final paper.
**Deliverable:** `MP3_Sensitivity_and_Comparison.pdf`.

### Marking Period 4 — Final Paper, Poster & Presentation
**Goal:** communicate the work.
**Deliverables:** `MP4_Final_Paper.pdf` (the polished paper), `MP4_Poster.pdf` (a conference-style A0 poster), and `MP4_Presentation.pptx` (a 10-slide talk).

---

## 6. What the results MEAN (this is what mentors will probe)

### 6a. Fitting the models
**"Fitting"** means: nudge a model's knobs until its curve passes as close as possible to the data points. The computer does this by minimizing the total gap (error) between curve and data.

But there's a trap: a model with *more knobs* can always bend to fit better — even if it's not truly better. So you can't just pick the model with the smallest error.

### 6b. AIC and Akaike weights (how we compare fairly)
The **Akaike Information Criterion (AIC)** scores a model as *(how well it fits)* **minus a penalty for each extra knob**. Lower is better. This rewards accuracy but punishes needless complexity — it enforces **parsimony** ("the simplest explanation that works wins").

An **Akaike weight** turns those scores into an easy-to-read probability: e.g., "there's an 88% chance this is the best model of the set." A rule of thumb: if two models are within about 2 AIC points, they're **statistically tied**.

**My result:**
- On the **breast** tumor, **Gompertz was the outright best** model (Akaike weight **0.88**).
- On the **lung** tumor, the more complex von Bertalanffy scored *slightly* better, but by only **1.0 AIC point** — a statistical tie — while using an *extra* knob. So by parsimony, **Gompertz is still the better choice**.
- The exponential and logistic models were **decisively rejected** on both.

This mirrors what the original real-data paper found. **Important honesty point:** because I generated the data from Gompertz parameters, Gompertz fitting well is partly *by construction*. So I frame the comparison honestly as: (1) proof that my fitting code correctly *recovers* the true parameters, (2) a demonstration of which models *can* mimic Gompertz-style data and which can't, and (3) a match to the published real-data ranking. Say this plainly — it turns a potential weakness into a sign of rigor.

### 6c. Sensitivity analysis (which knob matters most?)
I asked: if the parameters change, which one moves the outcome the most? Three methods:
- **Local sensitivity:** wiggle one parameter a tiny bit and see how much the tumor size responds. Result: a 1% increase in `a` raises day-20 size by about **7.5%** (very sensitive); `β` has a strong *negative* effect; the starting size `V₀` barely matters after a while — "the tumor forgets how it started."
- **One-at-a-time sweeps:** vary each knob across a wide range. Same conclusion, visually.
- **Global (Sobol) sensitivity:** the gold-standard method — vary *all* parameters together over their whole range and mathematically split the output's variability among them. I implemented this from scratch.

**The headline sensitivity result:** `a` and `β` dominate; `V₀` is nearly irrelevant. And critically, the first-order effects only add up to ~59% — meaning about **40% of the variation comes from `a` and `β` *interacting***. That's not a bug; it's built into the math, because the ceiling `K = V₀·e^(a/β)` mixes `a` and `β` together. **Consequence:** you can't pin down `a` and `β` separately unless your data reaches the plateau — a real, publishable limitation.

### 6d. Treatment results
- **Chemotherapy:** both kill-theories produce the expected "sawtooth" (drug knocks the tumor down, it regrows, repeat). Under Norton–Simon, big tumors near their ceiling are killed *less* effectively — a mathematical version of a real clinical problem.
- **Dose density:** giving the *same total drug* in a *denser* schedule drives the tumor to a lower low-point ("nadir") — this is the real rationale behind "dose-dense" chemotherapy. (Caveat I flag: my model has no toxicity limit, so it would naively over-recommend density.)
- **Radiation:** larger dose-per-session delivers disproportionately more kill (because of the "quadratic" term) — the core trade-off in real radiotherapy planning.

---

## 7. The honest limitations (rehearse these — they make you credible)

1. **Phenomenological, not mechanistic.** Gompertz fits the *shape* but contains no actual biology (no blood vessels, no immune system). It can't explain *why* its numbers are what they are.
2. **Weak identifiability.** Because outcomes depend mostly on the *ratio* `a/β`, if your data never reach the plateau you can't nail down the individual parameters or the true ceiling.
3. **Unphysical at tiny sizes.** The equation says a single cell would divide infinitely fast — obviously wrong at the very start.
4. **Deterministic and non-spatial.** One smooth curve; no randomness, no tumor shape or location.
5. **Description ≠ prediction.** The model that *fits past data* best is not always the one that *predicts the future* best. Any clinical use must be validated on prediction, not fit. (This is the single most important nuance in the whole field.)

---

## 8. The code, in plain language (a quick repo tour)

The project is a real, tested software package (GitHub-ready). The pieces:
- **`src/tumorgrowth/`** — the engine:
  - `models.py` — the five growth equations.
  - `treatment.py` — chemo and radiation.
  - `data.py` — builds the datasets from the real published parameters.
  - `fitting.py` — fits models and computes AIC.
  - `sensitivity.py` — local + global sensitivity analysis.
  - `plotting.py` — consistent figure styling.
- **`scripts/`** — run these to regenerate every figure, one file per marking period.
- **`tests/`** — 19 automated checks that the math is correct (all passing).
- **`data/`, `figures/`, `results/`** — generated data, images, and numbers.
- **`deliverables/`** — the PDFs, poster, presentation (and this guide).

**Why this is impressive to a technical mentor:** it's not a one-off notebook — it's reproducible (fixed random seed, one command rebuilds everything), tested, documented, and open-source (MIT license). I even caught and fixed two bugs during verification: unrealistic runaway tumor sizes, and a non-reproducible random seed.

---

## 9. Numbers & facts worth memorizing

- Two tumor types: **Lewis lung carcinoma** (mouse) and **LM2-4 breast** (human-in-mouse).
- Volumes in **mm³**, time in **days**; starting volume `V₀ = 1 mm³` (~1 million cells).
- Five models: exponential, power law, logistic, **Gompertz**, von Bertalanffy.
- Gompertz two forms; `r = β`, `a = β·ln(K/V₀)`, ceiling `K = V₀·e^(a/β)`.
- Gompertz peaks in speed at **37% (K/e)** of final size; logistic at 50%.
- **Gompertz best on breast (Akaike weight 0.88)**; tied-but-simpler on lung.
- Sensitivity: **`a` > `β` ≫ `V₀`**; ~**40%** of variation is the `a`–`β` interaction.
- Source paper: **Benzekry et al., 2014, *PLoS Computational Biology***.
- Key names: Gompertz (1825), Laird (1964), Norton (1988); AIC = Akaike; Sobol = global sensitivity; linear-quadratic = radiation model.

---

## 10. Anticipated mentor questions + strong answers

**Q: Why the Gompertz model specifically?**
A: It uses only two parameters yet captures the early-then-slowing growth of real tumors, its parameters are biologically meaningful, it has a clean closed-form solution, and it has a 60-year empirical track record. It's the field's default phenomenological model.

**Q: Is your data real?**
A: It's reconstructed from *real published parameters and the real measurement-error model* from Benzekry et al. (2014), because the raw per-animal numbers aren't openly downloadable. It's fully documented, and the pipeline accepts real raw data unchanged if I obtain it.

**Q: Doesn't generating data from Gompertz guarantee Gompertz wins?**
A: Partly — and I say so explicitly. That's why I frame the comparison as (1) validating that my code recovers the true parameters, (2) showing which alternative models can/can't mimic the data, and (3) matching the published real-data ranking — not as "proof" Gompertz is universally best.

**Q: What does AIC do?**
A: It scores fit quality but subtracts a penalty per parameter, so it rewards accuracy *and* simplicity. Akaike weights turn scores into probabilities; models within ~2 points are tied.

**Q: What's the most interesting finding?**
A: That `a` and `β` interact strongly (~40% of output variance), because the ceiling depends on their ratio. This makes the parameters hard to identify separately before the tumor plateaus — a genuine limitation with clinical implications.

**Q: What's the difference between description and prediction?**
A: Fitting past data well doesn't guarantee forecasting the future well; over-flexible models especially can fit yet fail to predict. This is the key caution for any clinical use.

**Q: What would you do next?**
A: Add real mechanistic biology (angiogenesis, immune response, drug resistance), fit to genuine raw longitudinal data, and — most importantly — validate the models on *prediction*, not just description.

---

## Glossary

- **Tumor volume (V):** how big the tumor is, in mm³.
- **dV/dt:** the instantaneous growth rate (how fast V is changing now).
- **Parameter / "knob":** a number in the equation you can tune (e.g., `a`, `β`, `K`).
- **Carrying capacity (K):** the maximum size the tumor levels off at.
- **Exponential growth:** fixed-percentage growth; never slows.
- **Specific growth rate:** growth speed *per unit size* (`(1/V)·dV/dt`).
- **Gompertz signature:** specific growth rate falls in a straight line vs. `ln(V)`.
- **Fitting / calibration:** tuning knobs so the model matches data.
- **RMSE:** typical size of the gap between model and data (lower = better fit).
- **AIC / AICc:** a fair score = fit quality − penalty per parameter (lower = better); AICc is the small-sample-corrected version.
- **Akaike weight:** probability a model is the best in the set.
- **Parsimony:** preferring the simplest model that works.
- **Sensitivity analysis:** finding which parameters most affect the outcome.
- **Sobol indices:** a global sensitivity method that splits output variability among parameters and their interactions.
- **Log-kill / Norton–Simon:** two theories of how chemotherapy kills tumor cells.
- **Linear-quadratic (LQ) model:** the standard model of radiation cell-kill.
- **Phenomenological model:** describes the pattern without modeling the underlying mechanism.
- **Deterministic:** no randomness — same inputs always give the same curve.

---

## 11. How to build this yourself, step by step

This is the hands-on version: if you had to recreate the project from an empty
folder, here is the exact order to do it in, what to build at each step, and how
to know each step worked. It's organized as a school year (the four marking
periods), so it doubles as a plan you can describe to a mentor. You do **not**
need to be an expert programmer — each step is small and checkable.

### Phase 0 — Set up your workshop (a few hours, before MP1)

1. **Install the tools.** Install Python (3.10+). You'll use five free libraries:
   `numpy` (math on arrays), `scipy` (solving equations & fitting), `matplotlib`
   (plots), `pandas` (tables), and `pytest` (automated testing).
   ```bash
   pip install numpy scipy matplotlib pandas pytest
   ```
2. **Make a clean folder layout.** Separate the *engine* from the *scripts* from
   the *outputs*:
   ```
   your-project/
     src/tumorgrowth/   ← the reusable code
     scripts/           ← files you run to make figures
     data/  figures/  results/  tests/  deliverables/
   ```
3. **Start version control.** `git init` on day one. Commit after every working
   step — it's your undo button and it proves your progress over the year.
4. **Milestone check:** open Python, type `import numpy, scipy, matplotlib`, and
   confirm no errors. You're ready.

### Phase 1 — MP1: understand, then build and test the models

**Goal for the quarter: read enough to understand the biology and math, then
have working, *tested* simulations of every model.**

5. **Read first, code second.** Read (a) a plain overview of tumor growth
   biology, (b) the Gompertz model, and (c) the Benzekry et al. (2014) paper
   that anchors this project. Take notes on *why* growth decelerates. This
   becomes your literature review.
6. **Write the simplest model first.** In `models.py`, write the exponential
   model as a plain function. Starting simple builds confidence:
   ```python
   import numpy as np
   def exponential(t, V0, a):
       return V0 * np.exp(a * t)
   ```
7. **Add the Gompertz model** (both forms) and the others (logistic, power law,
   von Bertalanffy). For each, write it as a formula `V(t)`. Keep every function
   tiny and documented.
8. **Sanity-check by plotting.** Write a script that plots all five from the same
   starting size (this becomes your "model zoo" figure). *Look* at it: does the
   exponential shoot off while the others level off? Good.
9. **Prove it with automated tests.** In `tests/`, write small checks such as:
   "the two Gompertz forms give the same numbers," and "each saturating model
   really levels off at its predicted ceiling `K`." Run `pytest`. This is the
   single most impressive habit you can show a mentor — you don't *hope* the math
   is right, you *prove* it.
10. **Milestone check (MP1 deliverable):** you can produce the model-zoo figure
    and all tests pass. Write it up as the MP1 report.

### Phase 2 — MP2: bring in data, treatment, and parameter studies

**Goal for the quarter: richer simulations — add real-parameter data and layer
treatment on top.**

11. **Build the datasets from real published numbers.** In `data.py`, take the
    Benzekry medians and error model and generate realistic per-animal curves
    with a **fixed random seed** (so results are reproducible). Save them as CSV
    files, and write a `data/README.md` explaining exactly where the numbers came
    from — being transparent here is part of the science.
12. **Study the knobs.** Sweep the Gompertz parameters `a` and `β` and plot how
    the final size and time-to-a-threshold change. This shows you *feel* how the
    model behaves.
13. **Add chemotherapy.** In a `treatment.py` file, model drug concentration over
    time and subtract a cell-kill term from the Gompertz growth. Implement both
    the log-kill and Norton–Simon versions and compare them on the same schedule.
14. **Add radiation.** Use the linear-quadratic model: each dose multiplies the
    tumor by a survival fraction; let it regrow in between. Compare a few
    fractionation schedules.
15. **Milestone check (MP2 deliverable):** you have figures of treatment and
    parameter sweeps, written up as a dated "findings journal."

### Phase 3 — MP3: fit, rank, and analyze sensitivity

**Goal for the quarter: turn observations into rigorous, defensible claims.**

16. **Fit the models to the data.** In `fitting.py`, use `scipy`'s `curve_fit` to
    tune each model's knobs to the data. Fit in *log space* (because volumes span
    huge ranges). Compute the error (RMSE).
17. **Rank the models fairly.** Compute the **AICc** for each (fit quality minus a
    penalty per parameter) and convert to **Akaike weights** (probabilities).
    Make a bar chart. This is how you compare a 2-knob model against a 3-knob one
    honestly.
18. **Do a local sensitivity analysis.** Nudge each parameter 1% and record how
    much the tumor size moves. Plot these "elasticities" over time.
19. **Do a global (Sobol) sensitivity analysis.** This is the advanced step: vary
    *all* parameters together and split the output's variability among them and
    their interactions. (You can implement the standard Saltelli/Sobol estimators
    with `numpy` — no special library needed.) Verify it on a toy equation whose
    answer you know.
20. **Write the strengths/weaknesses.** List honestly where Gompertz wins and
    where it fails (identifiability, no mechanism, etc.).
21. **Milestone check (MP3 deliverable):** the fits, the AIC ranking, and the
    sensitivity results — written up as the draft paper.

### Phase 4 — MP4: write and present

**Goal for the quarter: communicate the work clearly.**

22. **Write the final paper.** Structure it: Abstract → Introduction → Models →
    Data & Methods → Results → Discussion (including limitations) → Conclusion →
    References. Pull in the figures you already generated. (Typeset it in LaTeX
    for clean equations, or any tool you're comfortable with.)
23. **Make the poster.** One big landscape page, 3 columns, following the story:
    motivation → model → data → results → conclusions. Big visuals, few words.
24. **Make the slides.** ~10 slides, one idea each, every slide with a visual.
    Rehearse the "one-breath" summary from Section 0.
25. **Milestone check (MP4 deliverables):** final paper, poster, and slide deck.

### Cross-cutting habits (do these all year)

- **Reproducibility:** fix your random seed, and keep a single script that
  regenerates *every* figure with one command. If you can't rebuild it, you
  can't trust it.
- **Test as you go:** every time you add math, add a check for it.
- **Commit often** with clear messages — your git history *is* your progress log.
- **Write down the honest caveats** the moment you notice them; they're the most
  credible part of any scientific write-up.

### If you get stuck

- A model curve looks wrong → plot it alone and check it hits the ceiling `K` and
  starts at `V₀`.
- A fit won't converge → give the fitter better starting guesses and bounds, and
  fit in log space.
- Numbers change between runs → you forgot to fix the random seed (this exact bug
  happened in development and was caught during verification).
- Something's off → write a tiny test that isolates the piece; the test usually
  reveals the bug.

**The mindset in one line:** build the smallest correct piece, prove it works,
then add the next piece. A year of small, verified steps is exactly how this
whole project was made.

