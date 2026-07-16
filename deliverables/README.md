# Deliverables

Written deliverables for the year-long independent study, organized by the four
marking periods described in the project proposal. All PDFs are typeset in
LaTeX; the sources are in [`tex/`](tex/) and rebuild against the figures in
[`../figures/`](../figures/).

| Marking period | Proposal requirement | Deliverable |
|---|---|---|
| **MP1** — Research & Foundations | *"proof of creation of initial simulations"* | [`MP1_Research_Foundations.pdf`](MP1_Research_Foundations.pdf) — literature review, the Gompertz model derived, and the first validated simulations |
| **MP2** — Simulations & Treatment | *"journal of observed findings from manipulation of parameters"* | [`MP2_Findings_Journal.pdf`](MP2_Findings_Journal.pdf) — dated notebook: parameter studies, chemotherapy, radiotherapy |
| **MP3** — Sensitivity & Analysis | *"drafts of paper discussing findings"* | [`MP3_Sensitivity_and_Comparison.pdf`](MP3_Sensitivity_and_Comparison.pdf) — calibration, AIC model ranking, local + global sensitivity, strengths/weaknesses |
| **MP4** — Final presentation | *"research poster and slideshow"* + final paper | [`MP4_Final_Paper.pdf`](MP4_Final_Paper.pdf), [`MP4_Poster.pdf`](MP4_Poster.pdf) (A0), [`MP4_Presentation.pptx`](MP4_Presentation.pptx) (10 slides) |

## Rebuilding a PDF

```bash
cd tex
pdflatex <name>.tex && bibtex <name> && pdflatex <name>.tex && pdflatex <name>.tex
```

(The poster has no bibliography, so a single `pdflatex MP4_Poster.tex` — run
twice — suffices.)
