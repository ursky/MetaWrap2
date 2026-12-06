# README figures

Scripts that regenerate the benchmark figures `../../README.md` embeds. Each holds the counts it
plots, so a figure can be checked against the tables in `../../docs/benchmarks.md` without leaving
the repository.

| script | figure |
|---|---|
| `e2e_pipelines_clean_hq.py` | `docs/figures/e2e_pipelines_clean_hq.png` |

Run one from this directory:

```
python e2e_pipelines_clean_hq.py
```

The other figures in `docs/figures/` predate these scripts and are regenerated outside this
repository.
