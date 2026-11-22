# Risk-driven and conformity-driven protection jointly determine endemic infection but not its stability

MATLAB code and data for Figures 1–7 of the manuscript by Yanyu Shao, Liangjian Hu, Meili Li and Junling Ma (submitted to *PLOS Computational Biology*). The numerical methods are described in the Methods section of the manuscript.

## Requirements

- MATLAB R2024a
- [MatCont 7.6](https://sourceforge.net/projects/matcont/), needed only to recalculate periodic orbits

## Reproduce the figures

Open this folder in MATLAB and run:

```matlab
Fig_CA_CN       % Figure 1
Plot_Fig2_5     % Figures 2-5
Plot_Fig6       % Figure 6
Plot_Fig7       % Figure 7
```

The periodic-orbit and heat-map data are read from `source_data/`. Figures are saved to `generated_figures/`.

## Recalculate from scratch

**Periodic orbits.** Add MatCont and its subfolders to the MATLAB path. Run the `Plot` script first, because it provides the Hopf points where continuation starts. Then run the continuation script and the `Plot` script again:

```matlab
Plot_Fig2_5
Calculate_Periodic_Orbits_Fig2_5
Plot_Fig2_5
```

Do the same for Figures 6 and 7.

**Heat map.** Set `recompute = true` in `Fig_CA_CN.m`. This simulates the full system at 81 × 81 parameter points and takes considerably longer.

## Files

| Script | Figure |
|---|---|
| `Fig_CA_CN.m` | 1 |
| `Plot_Fig2_5.m`, `Calculate_Periodic_Orbits_Fig2_5.m` | 2–5 |
| `Plot_Fig6.m`, `Calculate_Periodic_Orbits_Fig6.m` | 6 |
| `Plot_Fig7.m`, `Calculate_Periodic_Orbits_Fig7.m` | 7 |

- `source_data/`: heat-map data, periodic-orbit data and bifurcation event tables (CSV and MAT)
- `generated_figures/`: equilibrium data and figures (PDF, PNG, FIG)

## License

This project is licensed under the MIT License. See `LICENSE`.
