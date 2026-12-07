# Route 2

Route 2 estimates a person's unobserved reference state from an altered observation and a qualifying cohort with observations before and after onset. The paper's route-specific assumptions and guarantees should be read alongside the paper itself.

## Included here

The current repository implementation of Route 2 is organized at these paths:

- [`src/reference_state_recovery/exp16.py`](../../../src/reference_state_recovery/exp16.py) — linear simulation across seven alteration settings.
- [`examples/worked_example.py`](../../../examples/worked_example.py) — worked example using one estimation cohort, one calibration cohort, and ten new people.
- [`results/`](../../../results/) — reference JSON outputs and the generated visualization.

The implementation is a simulation demonstration; it does not implement Routes 1 or 3 and does not validate the method on patient data. See the [root README](../../../README.md) for installation and run instructions.

