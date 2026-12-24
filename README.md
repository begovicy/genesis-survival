<p align="center">
  <img src="assets/cover.png" width="100%" alt="genesis-survival research project cover" />
</p>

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

See [validation notes](docs/validation.md) for hand-calculated checks. Clinical and external statistical validation have not been performed. MIT license.

## Computational demonstration

![Kaplan-Meier estimation on fabricated example cohorts, not patient data.](assets/demo.gif)

Kaplan-Meier estimation on fabricated example cohorts, not patient data. This animation is generated from the implementation and its documented example, not a measured physical or clinical experiment. [MP4 video](assets/demo.mp4) | [Result still](assets/result.png) | [Open media generation source](https://github.com/begovicy/begovicy/blob/main/tools/render_media.py).

## Actual command-line output

![Captured output from a real execution of the CLI](assets/cli-preview.png)

This image renders an excerpt of actual output, not a separate graphical interface. [Full captured output](assets/cli-output.txt) · [Reproduction script and example fixtures](https://github.com/begovicy/begovicy/blob/main/tools/capture_cli.py). The capture uses public or fabricated example inputs; temporary directory paths are redacted.
