# Extreme Event Attribution

This repository brings together an extreme heat attribution manuscript, R
analysis code for two case studies, and supporting research materials. The
working manuscript, *Statistical Inference for Extreme Heat Attribution:
Nonstationary Extreme Value Models and a European Case Study*, examines how
global mean surface temperature (GMST) enters nonstationary generalized extreme
value (GEV) models and how fitted tails affect risk ratios, attributable
fractions, and return-level changes.

## Case studies

| Case study | Where to start | Scope |
| --- | --- | --- |
| 2026 European heatwave | [Analysis scripts](WWA_EU_heatwave_2026/Code/) and [working manuscript](manuscript/main.tex) | GEV fits for regional three-day temperature extremes across four daytime and two nighttime temperature products. The manuscript uses saved provisional estimates and bootstrap intervals. |
| 2021 Pacific Northwest heatwave | [PNW project README](WCRP_PNW_heatwave_2021/README.md) | Regional extremes, Seattle–Princeton joint heat, and the Smith GEV and seasonal point-process reproduction. See the [WCRP research workflow](https://github.com/SiyanWang-uconn/wcrp_attribution/blob/main/WORKFLOW.md) for current progress, open checks, and planned work. |

## Repository guide

| Path | Contents |
| --- | --- |
| [`manuscript/`](manuscript/) | LaTeX working draft, [bibliography](manuscript/reference.bib), and [saved tables and figures](manuscript/assets/) used in the draft. |
| [`meeting_material/`](meeting_material/) | [Meeting minutes](meeting_material/meeting_minutes.md) and a [meeting template](meeting_material/template.md). |
| [`references/`](references/) | Literature PDFs and a [reference list](references/reference_list.md). |

## Build the manuscript

From the repository root, with GNU Make and a LaTeX installation that includes
`latexmk`, run:

```sh
make main
```

The build uses the figures and bibliography already in the repository.
For a new European analysis run, configure the input paths in
[`WWA_EU_heatwave_2026/Code/config/paths.R`](WWA_EU_heatwave_2026/Code/config/paths.R)
and run the relevant R script section by section in RStudio. Rerunning the
analysis requires the source datasets and fitting settings described in the
manuscript's provenance appendix.

## Maintain the PNW code and progress

Make PNW code and progress-summary changes in the [WCRP source repository](https://github.com/SiyanWang-uconn/wcrp_attribution/tree/main/Code).
A push to WCRP `main` that changes `Code/` triggers the one-way sync into
`WCRP_PNW_heatwave_2021/` here. The PNW project README describes the update
steps and links to the shared research progress record.

Check the [sync history](https://github.com/SiyanWang-uconn/wcrp_attribution/actions/workflows/sync-pnw-code.yml)
to see whether a WCRP update reached this repository.
