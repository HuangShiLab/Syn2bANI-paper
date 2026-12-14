# Syn2b-paper / Syn2bANI-paper pipeline coordination

## Shared pipeline contract

The repositories intentionally share census execution code. Paper-specific
post-processing remains independent.

| Stage | Shared code | Canonical behavior |
|---|---|---|
| GTDB structural census worker | `scripts/gtdb_census/census_worker.py` | Cross-block tasks accept either genome orientation; diagonal tasks own within-block rows. |
| GTDB skani ANI pass | `scripts/gtdb_census/skani_ani_pass.py` | Stream skani triangle output; do not build a dense matrix; atomic per-cluster output. |
| GTDB census merge | `scripts/gtdb_census/merge_census.py` | Preserve exact pair/positive counts; sample per-cluster medians to bound memory. |
| HROM census worker/merge/ANI | shared scripts under `scripts/hrom_census/` | Keep byte-identical with the coordinating repository unless a repository-specific output schema requires a fork. |
| Post-census robustness, taxonomy, figures | Syn2b-paper only | Do not mirror into Syn2bANI-paper unless both papers use the claim. |

## Drift policy

1. Before changing a shared stage, inspect the corresponding path in
   `/Users/macstudio/Downloads/Syn2bANI-paper/scripts`.
2. If either copy changes an output schema, task-partition rule, invocation, or
   memory behavior, apply the change to both repositories in the same
   coordination commit series.
3. Record the reason and source commit in the commit message.
4. Keep paper-only additions outside shared pipeline files or explicitly move
   them to a paper-specific module.

## 2026-12-14 synchronization

- Adopted the newer Syn2bANI implementations for the three GTDB stages above.
- Fixed the missing `task_args` helper in `skani_ani_pass.py`; this helper must
  expand cluster jobs into the exact positional signature consumed by
  `run_cluster`.
- Retained the Syn2b-paper HROM post-census documentation and scripts that are
  absent from the coordinating repository.
