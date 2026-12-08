# Results

This folder contains reference outputs for the route simulations and worked example:

- `simulation_results.json` — Route 2 summaries for seven alteration settings.
- `route1_simulation_results.json` — Route 1 errors by post-onset visit count.
- `route3_simulation_results.json` — Route 3 constraint rank and remaining dimension by channel count.
- `worked_example_results.json` — estimates, errors, ranges, and set membership for the worked example.
- `worked_example.png` — generated visualization from the worked example.

Run `rsr-simulate`, `rsr-route1-simulate`, or `rsr-route3-simulate` to regenerate the corresponding simulation JSON. Run `python3 examples/worked_example.py` from the repository root to regenerate the worked-example JSON and PNG. These commands overwrite their output files. See the route READMEs for scope and assumptions.
