# gctasim

A simulation of Global Cumulative Treatment Analysis (GCTA; Shrager 2013, arXiv:1308.1066)
against usual care, randomized trials, and adaptive trials, on an invented cancer-like disease.

Every regime treats the same patients, with the same drugs and the same luck. Only `world.py`
knows the truth. Regimes see routine observations and must learn the rest.

| File | What it holds |
|---|---|
| `params.py`, `locked.json` | the disease; defaults were fixed before regimes were compared |
| `world.py` | tumors, drugs, resistance, toxicity, death |
| `ada.py` | the Adaptive Decision Algorithm: learns from patients, ranks options |
| `regimes.py` | usual care, GCTA and its variants, the all-knowing oracle |
| `trials.py` | randomized and adaptive trials |
| `people.py` | doctors and patients who override advice |
| `circle_c.py` | deep study of patients with no good options |
| `efficiency.py`, `metrics.py` | outcome measures |
| `stage1.py` ... `stage7.py`, `switching.py`, `duds.py` | experiments |
| `paper/` | the paper; `make_results.py` builds its tables and figures from `runs/` |
| `runs/` | one timestamped folder per run: parameters, tables, graphs, code version |
| `seshsums/` | summaries of work sessions; start with the latest |

    conda env create -f environment.yml
    conda run -n gcta python -m pytest tests
    conda run -n gcta python stage5.py confirm 30
