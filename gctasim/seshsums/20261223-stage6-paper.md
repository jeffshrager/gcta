# Session summary, 2026-12-23: stage 6, worlds built to break GCTA, and the paper

## Result (`runs/20261223000433-stage6/`, 16 paired histories, seeds 200 and up)
Months lived of 36:
| | Default | Mirages 20% | Mirages 40% | Either-or | Bad data | All at once |
|---|---|---|---|---|---|---|
| Usual care | 14.7 | 14.7 | 14.7 | 14.7 | 14.7 | 14.7 |
| Trials, progression endpoint | 15.6 | 14.9 | 14.4 | 15.4 | 15.6 | 14.5 |
| Trials, survival endpoint | 15.3 | 15.2 | 15.1 | 15.3 | 15.3 | 14.9 |
| Adaptive trials | 16.2 | 15.2 | 14.6 | 16.2 | 16.2 | 14.8 |
| GCTA, full | 18.6 | 14.3 | 13.9 | 17.9 | 18.0 | 13.8 |
| GCTA + safety stop + death watch | 18.2 | 16.2 | 15.2 | 17.5 | 17.6 | 14.9 |

- GCTA loses when drugs can improve scans without slowing the disease ("mirages"):
  about 1 month worse than survival-endpoint trials, no better than usual care.
- Trials that rely on scans are fooled too: progression trials approved 61 of 84
  mirages, adaptive trials 86 of 87, survival trials 3 of 87.
- A wrong drug model, or late and missing data, costs GCTA only about 0.6 months.
- Death watch (compare deaths with what scans predict) brings GCTA back to about level
  with survival trials or slightly ahead. It costs about 0.5 months when scans are honest.
- Safety stop: harmful-drug patients 24 -> 16 per drug; no change in mean survival.

## Why full GCTA puts so many patients on duds (`runs/20261223001348-duds/`)
Trials never try about 30% of duds. 78% of full GCTA's harmful-drug patients got there by
override (19 per drug, 7 if everyone complies). Mediocre drugs are mostly its own choice.

## Paper
`paper/gctasim.tex`. Open: affiliation, co-authors, wording of the Claude acknowledgment.

## Next, if wanted
A joint model of scans and survival (better than the death watch); weaker mirages, to
find how misleading scans must be before GCTA loses; platform trials with shared controls.
