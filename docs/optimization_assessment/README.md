# Split-event scan: optimization assessment (historical)

Before the benchmark's current tool versions existed, the split-event scan of both tools was
profiled on the Hornung & Terrapon networks, and the steps that would make it faster were
written down. Most of them were then implemented upstream:

| tool | assessed version | optimized in |
|---|---|---|
| domainator | 1.0.0-rc.3, `3f2dc42` | `e9ad233` |
| domainatoredux | `1954a94` | `828d55e`, `1076d69` |

- [`domainator_split_event_optimization.md`](domainator_split_event_optimization.md) and
  [`domainatoredux_split_event_optimization.md`](domainatoredux_split_event_optimization.md):
  the assessments, as written at the time.
- [`prototypes/`](prototypes/): the microbenchmarks behind their measured numbers.
- [`before_optimization/`](before_optimization/): the benchmark's timing tables from the
  assessed versions (same machine, same networks), for before/after comparisons. Its
  `env.json` records the versions and hardware.
