# Route 3 — records and laws about the person

Route 3 combines the person's post-onset system with constraints from that person's own records or from laws that remain valid for them. It does not require later visits or another person's disease-related changes.

## Evidence channels

Each channel specifies three things: a premise under which it is valid, the constraint it adds to the candidate reference set, and a miss probability. The paper's examples include an old measurement or stored sample, an unchanged balance relation or measured row, an integral-control set point with bounded shift, a pre-onset wearable window, a remission or staged observation, a healthy relative's dynamics, and a dose-response experiment. Some are data-based channels; others rely on conjectures or open empirical hypotheses.

The reported set is the intersection of the baseline set with all chosen channel constraints. Adding a channel cannot enlarge that set. If the channel premises hold and the channels are fixed in advance, the joint miss probability is bounded by the sum of their miss probabilities. For exact linear level constraints, `p` independent constraints identify a `p`-dimensional reference; fewer leave unconstrained directions.

The paper presents many clinical channels as open probes to test, not established clinical methods. See paper §7 and Appendix E.

## Runnable demonstration

`python3 -m reference_state_recovery.route3` simulates independent exact linear evidence constraints on a four-dimensional reference state. It reports the constraint rank and remaining candidate-set dimension as channels are added. This isolates the paper's linear-identification point; it does not model the reliability or clinical validity of any particular evidence channel. The default output is `results/route3_simulation_results.json`; use `--seed`, `--replicates`, or `--output PATH` to change the run.
