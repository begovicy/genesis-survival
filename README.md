# genesis-survival

An offline, dependency-free implementation of Kaplan-Meier estimation for right-censored time-to-event data. Designed for transparent computational biology methodology experiments, not clinical decisions.

## Methods

- Risk sets with tied observed events and censoring at the same time (events precede censoring).
- Product-limit survival estimates and Greenwood variance.
- Pointwise 95% log-minus-log transformed Greenwood intervals for survival strictly between zero and one; boundary intervals are reported as null.
- Median survival (first time survival reaches 0.5, null if not reached).
- Restricted mean survival time (area under the step function through a user-specified horizon within observed follow-up).

## Run

Python 3.10+.

```sh
python -m unittest -v
python genesis.py examples/synthetic.csv --tau 4
```

CSV requires time, event and group columns. Event 1 is the observed endpoint; 0 is right censored. Use consistent time units and a shared time origin. Each row represents a distinct participant or independent observational unit. The bundled data are fabricated numerical fixtures, not patient records.

## Methodological boundaries

The estimator assumes independent observations and noninformative right censoring. Delayed entry, interval censoring, competing risks, clustered observations, adjusted treatment effects, and informative censoring are not supported. Pointwise intervals are asymptotic, not simultaneous bands. Restricted means are descriptive estimates, not causal effects; no uncertainty interval is supplied for RMST. The tool does not infer diagnoses, recommend treatment, claim drug efficacy, or replace medical/statistical review.

See [validation notes](docs/validation.md) for hand-calculated checks. The numerical verification suite includes 500 seeded synthetic cohorts compared with a separate exact-rational reference and 150 median boundary cases. See [verification contract](docs/verification.md). Clinical and external statistical validation have not been performed. MIT license.

## Computational demonstration

[Watch the simulation GIF](assets/demo.gif)

Kaplan-Meier estimation on fabricated example cohorts, not patient data. This animation is generated from the implementation and its documented example, not a measured physical or clinical experiment. [MP4 video](assets/demo.mp4) | [Result still](assets/result.png) | [Open media generation source](https://github.com/begovicy/begovicy/blob/main/tools/render_media.py).

## Example output

[Captured CLI output](assets/cli-output.txt) from the documented example. [Reproduction script](https://github.com/begovicy/begovicy/blob/main/tools/capture_cli.py).

### Analysis extension

Repeat --landmark TIME to report right-continuous survival, pointwise interval and risk counts before/after that time, within every cohort's observed follow-up. Not a clinical prediction.

### Advanced numerical diagnostics

Compare two distinct groups at shared observed landmark times with the CLI below. The difference is comparison minus reference survival probability; the two risk counts and pointwise intervals are preserved. No contrast confidence interval, causal effect or hypothesis test is implied.

    python genesis.py examples/synthetic.csv --tau 4 --landmark 1 --landmark 2 --landmark 3 --landmark 4 --reference A --comparison B

![Computed diagnostic walkthrough](docs/landmark-contrast.gif)

[MP4](docs/landmark-contrast.mp4) | [Full-size result](docs/landmark-contrast.png)

Reproduce with Python, Pillow and FFmpeg: python tools/render_diagnostics.py. The graphs use bundled illustrative inputs and actual numerical results.
