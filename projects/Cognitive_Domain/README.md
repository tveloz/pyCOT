# Cognitive_Domain

Paper: **"The Cognitive Domain of a Chemical Organization: What Perturbations Can a
Self-Maintaining System Withstand?"** (Veloz & Baldera), target: *Artificial Life*.

## Layout

| Path | Content |
|---|---|
| `paper/main.tex`, `paper/main.pdf` | the paper (pdflatex + bibtex; `biblio.bib` = 2025 draft refs, `new_refs.bib` = added refs) |
| `paper/figures/` | PNG figures (`Dyn0.png`, `dyn-possibilities.png` come from the 2025 draft) |
| `paper/generated/{farm,ecoli}.json` | every number quoted in the case studies |
| `scripts/run_paper_analysis.py` | farm + e_coli_core analysis, writes `paper/generated/*.json` |
| `scripts/make_figures.py` | figures from the JSON files |
| `scripts/genome_scale_check.py` | LP layer on iML1515 (section "Genome scale", ~3 min) |
| `tests/validate_cognitive_domain.py` | cross-validation on e_coli_core, BIOMD0000000183, iAB_RBC_283 |
| `networks/RN0*.txt` | the RN0 example of the draft, with and without the toxin |

Library code: `src/pyCOT/analysis/cognitive_domain/` (space, domain, control, cone,
transitions — the last is exploratory material for the follow-up paper on transitions).
Unit tests: `python -m pytest src/pyCOT/tests/cognitive_domain -q` (95 tests).

## Reproduce

```
python projects/Cognitive_Domain/scripts/run_paper_analysis.py farm ecoli
python projects/Cognitive_Domain/scripts/make_figures.py
cd projects/Cognitive_Domain/paper && pdflatex main && bibtex main && pdflatex main && pdflatex main
```

## Status (2026-12-16)

- Full draft written (about 21 pages of text + references at 11pt).
- Open items for the authors: acknowledgments/grant numbers (marked TODO in `main.tex`);
  decide whether to shorten to the journal's length; the Dropbox folder
  `papers/InPreparation/CognitiveDomain/` holds the assessment/plan and the notes for
  the follow-up paper on identity change (enacted transitions, "killing" typology).
- Exact cone enumeration does not finish for e_coli_core organizations with >= 80
  reactions in the pure-Python double description; the LP layer is unaffected.
