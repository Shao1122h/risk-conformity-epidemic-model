# Risk-driven and conformity-driven behavior jointly constrain epidemic outcomes

## Reproduce the manuscript figures

Run these commands from this package folder in MATLAB R2024a.

```matlab
Fig_CA_CN
Plot_Fig2_5
Plot_Fig6
Plot_Fig7
Plot_Fig8(true)
Plot_Fig9(true)
```

- **Fig. 1** uses the bundled cost scan by default. The scan starts from
  `xR(0) = xF(0) = 0.55`, `I(0) = 0.08`, and `M(0) = 0.10` at every cost pair.
  Set `recompute = true` in `Fig_CA_CN.m` to rerun the full 81-by-81 scan.
- **Figs. 2–7** recompute the equilibrium branches and plot the archived
  periodic-orbit envelopes. The default publication setting draws the
  envelopes in Figs. 4, 6, and 7.
- **Figs. 8 and 9** run the model and export the current two-panel figures and
  their data when called with `true`. Calling `[fig,D] = Plot_Fig8()` or
  `[fig,D] = Plot_Fig9()` returns the figure and data in MATLAB.

| Manuscript figures | Output directory | PDF file stem |
| --- | --- | --- |
| Fig. 1 | `generated_figures/CA_CN` | `CA_CN_heatmaps` |
| Figs. 2–5 | `generated_figures/alpha_p` | `beta_R_2x2_with_matcont_envelope`, `beta_F_2x2_with_matcont_envelope`, `beta_I_2x2_with_matcont_envelope`, `beta_Phi_2x2_with_matcont_envelope` |
| Fig. 6 | `generated_figures/D` | `beta_D_compare_I_Phi_2x2` |
| Fig. 7 | `generated_figures/BC` | `beta_BC_compare_I_Phi_2x2` |
| Fig. 8 | `generated_figures/B0` | `B0_effects` |
| Fig. 9 | `generated_figures/switching` | `switching_mechanisms` |

For the manuscript LaTeX project, the last two PDFs correspond to
`B0_comparison.pdf` and `Switching_comparison.pdf`, respectively.

## Recompute the periodic-orbit envelopes

Install MatCont 7.6 and put it on the MATLAB path before running the
continuation scripts. For each workflow, the first plotting call creates
the equilibrium data used to initialize continuation. The final call
plots the new envelopes.

| Manuscript figure(s) | Run in order |
| --- | --- |
| Figs. 2–5 | `Plot_Fig2_5`, `Calculate_Periodic_Orbits_Fig2_5`, `Plot_Fig2_5` |
| Fig. 6 | `Plot_Fig6`, `Calculate_Periodic_Orbits_Fig6`, `Plot_Fig6` |
| Fig. 7 | `Plot_Fig7`, `Calculate_Periodic_Orbits_Fig7`, `Plot_Fig7` |

With the supplied envelopes present, `Calculate_Periodic_Orbits_Fig2_5`
reuses the stored branches from Hopf points and recomputes branches
initialized near the boundary-cycle bifurcation. Set `reuseStage1 = false`
in that script to recompute both stages. Full cost scans and continuation
runs can be substantially slower than reproducing figures from stored data.

The plotters use the stored numerical stability flags for the archived
orbits. The continuation scripts use maximum nontrivial Floquet modulus
below `1 + 1e-6` as the plotting cutoff. Values close to unity should be
interpreted as near-critical. The archived Fig. 7 branches include
continuations stopped at a point limit or numerical stop, so the displayed
ranges describe the branches traced.

## Source data for Figs. 8 and 9

All exported source data are written to `source_data/`.

| File | Contents |
| --- | --- |
| `Fig8_outcome_grid.csv` | One row per `(B0, xF0)` combination. Outcome codes are 1 for endemic infection, 2 for the disease-free equilibrium, and 0 for unresolved. Settling times and finer-step checks are included. |
| `Fig8_trajectories.csv` | The three infection and behavior trajectories, with the corresponding `B0` and `xF0` values. |
| `Fig8_data.mat` | Parameters, outcome grid, trajectories, and numerical validation returned by the function. |
| `Fig9_states.csv` | Initial states A and B and the Case I and Case II equilibrium points displayed in the figure. |
| `Fig9_cycle.csv` | One period of the Case II orbit. Fig. 9a repeats the infection series three times. |
| `Fig9_data.mat` | Parameters, initial states, equilibria, orbit, Floquet multipliers, and convergence checks returned by the function. |

Here `I` is total infection prevalence, `Phi` is aggregate protection
coverage, and `M` is perceived infection risk. The compartment columns
`InR`, `IaR`, `InF`, and `IaF` are fractions of the full population.
`xR`, `xF`, and `xF0` are fractions within the indicated behavioral class.
