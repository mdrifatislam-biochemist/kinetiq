# Examples

All data sets in `data/` are **simulated** from known parameter values with random noise,
by `make_example_data.py`. The true values are written in the first lines of each file,
so you can check that kinetiq recovers them. They are not real measurements.

| File | Experiment | True parameters | Try |
|---|---|---|---|
| `michaelis_menten.csv` | Triplicates as columns (wide format) | Vmax = 12, Km = 8 | `kinetiq fit examples/data/michaelis_menten.csv` |
| `substrate_inhibition.csv` | Duplicates as rows | Vmax = 50, Km = 15, Ksi = 250 | `kinetiq fit examples/data/substrate_inhibition.csv` |
| `competitive_inhibition.csv` | 4 inhibitor concentrations | Vmax = 100, Km = 10, Ki = 8 | `kinetiq fit examples/data/competitive_inhibition.csv` |
| `dose_response.csv` | IC50, duplicates | IC50 = 0.4, Hill slope = 1.2 | `kinetiq fit examples/data/dose_response.csv` |

Add `--bootstrap 1000 --seed 1` for bootstrap confidence intervals.
