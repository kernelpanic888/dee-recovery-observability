# Recovery and Observability in a Reduced DEE Model

Aleksey Salkutsan · ORCID [0009-0006-8717-0492](https://orcid.org/0009-0006-8717-0492) · computational research note v0.1.0 · 7 December 2026.

[Zenodo DOI 10.5281/zenodo.24945481](https://doi.org/10.5281/zenodo.24945481) · [English reader](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/dee-recovery-observability/en.html) · [Русский ридер](https://chertogi-razuma-research.kernelpanic888.chatgpt.site/readers/dee-recovery-observability/) · [PDF](paper/DEE-Recovery-Observability-EN-v0.1.0.pdf).

## Result and scope

Independent numerical study of Gerald T. Dahlberg Jr.'s published **reduced radial DEE matter model on a fixed background**. 48 held-out perturbations, 8 calibration trajectories, 8 explicitly modified damped controls, on 401/801/1601 nodes: 192 nonlinear trajectories. No sustained recovery in 48 undamped held-out conditions by t=40; all 8 damped controls recover. Classification agrees across grids. At 801 nodes mean normalized trajectory errors: exact full initial state 0.07754; full initial state projected to 16 modes 0.23507; 3 sensors 2.85573; 7 sensors 0.62532. The oscillatory held-out profile exceeds the selected representation's cutoff.

The absence of full-state energy-norm decay in the closed conservative reduction is expected. The study distinguishes conservation, recovery, observation and prediction. It does not establish full Einstein–matter stability, experimental validation, a fundamental sensor impossibility result or a universal physical law.

## Attribution

Original DEE framework and source code: **Gerald T. Dahlberg Jr.** Frozen source commit `79219a39b2a3ccd2b7bdf2b33ba5f735bd79289c`; see `experiment/reproduce/evolve_dee_reduced.py` and `ORIGINAL_DEE_LICENSE`. No endorsement or co-authorship by Gerald is implied. Lina (AI assistant) contributed implementation, calculation, checking and reader preparation under Aleksey Salkutsan's direction.

## Reproduction

```sh
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python experiment/heldout_test.py
```

The script overwrites its own `experiment/results_*.json` and `experiment/traces_*.npz` with a fresh run. The frozen protocol is `experiment/heldout_protocol.json`, SHA-256 `41e5168a4059e901274f680127a24c733bec0aab633831551050c24622466ae0`. Sensor input ends at actual t<=1. A preliminary nearest-step sampling issue was corrected and the full test rerun; these files contain only final results. Calibration outcomes select regularization; held-out outcomes do not. Python 3.9/NumPy 2.0+ were used; exact versions are in `experiment/validation.json`. Raw traces, per-case CSV and all three grid reports are included.

Both `reader/index.html` and `reader/en.html` are self-contained HTML: no local file dependencies or runtime network libraries. Public references and release downloads remain external. The PDF has 12 contextual references, divided into DEE and TMI/IPD/FIP sources.

## Primary references

DEE: [v2.1](https://doi.org/10.5281/zenodo.21477633), [helical perturbation framework](https://doi.org/10.5281/zenodo.22074096), [Run 43](https://doi.org/10.5281/zenodo.24330220).

Our programme: [TMI mathematical abstraction v1.2](https://doi.org/10.5281/zenodo.24453736), [TMI full edition v0.4](https://doi.org/10.5281/zenodo.24454162), [Interface Physics Lab v0.16.0](https://doi.org/10.5281/zenodo.24943791). The historical lab release does not contain this new DEE test.

## License

New note, readers, code and data: CC BY 4.0, except the original DEE code, which retains its original MIT license (`ORIGINAL_DEE_LICENSE`). Cite both the original model and this independent experiment when using the corresponding materials.
