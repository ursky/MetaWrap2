# README figures

Scripts that write the figures `../../README.md` embeds. Each holds the numbers it plots as Python
literals and reads nothing from disk, so a figure can be checked against the tables in
`../../docs/benchmarks.md` without leaving the repository.

| script | figure | what it shows |
|---|---|---|
| `figure_1.py` | `docs/figures/figure_1.png` | the pipeline, the consolidation step and the downstream modules; a schematic |
| `figure_2.py` | `docs/figures/figure_2.png` | end-to-end pipelines on six datasets |
| `figure_3.py` | `docs/figures/figure_3.png` | consolidators given the same bin sets |
| `figure_4.py` | `docs/figures/figure_4.png` | co-assembly grouping against MAGNETO and Bin Chicken |
| `figure_5.py` | `docs/figures/figure_5.png` | read filtering before assembly |
| `e2e_pipelines_clean_hq.py` | `docs/figures/e2e_pipelines_clean_hq.png` | clean MAGs per end-to-end pipeline, embedded in `docs/benchmarks.md` |

Run one from this directory:

```
python figure_2.py
```

Each writes a 300 dpi PNG reduced to a 256-colour palette, which keeps every file under the 512 KB
limit `dev/check_release.sh` enforces. Without Pillow the PNG is written unquantised and may exceed
it.

The other figures in `docs/figures/` have no script here and are regenerated outside this
repository.
