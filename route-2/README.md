# Route 2

Route 2 estimates a person's unobserved reference state from one altered observation and a qualifying cohort with observations before and after onset. The current experiment studies the linear, alteration-centred case.

## Included implementation

- [`../src/reference_state_recovery/exp16.py`](../src/reference_state_recovery/exp16.py) — simulation across seven alteration settings.
- [`../examples/worked_example.py`](../examples/worked_example.py) — worked example with estimation and calibration cohorts and ten new people.
- [`../results/`](../results/) — reference simulation summaries and worked-example outputs.

The implementation uses simulated data and does not validate the method on patient data. Its assumptions and run instructions are documented in the [root README](../README.md).
