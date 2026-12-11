# Risk-driven and conformity-driven behavior jointly constrain epidemic outcomes

## Reproduce the manuscript figures

Run the following commands from the repository directory in MATLAB R2024a.

```matlab
Fig_CA_CN
Plot_Fig2_5
Plot_Fig6
Plot_Fig7
Plot_Fig8
Plot_Fig9
```

All plotting scripts automatically export the figures and source data.

- **Fig. 1** uses the saved cost-scan data by default. The scan starts from
  `xR(0) = xF(0) = 0.55`, `I(0) = 0.08`, and `M(0) = 0.10` at every cost pair.
  Set `recompute = true` in `Fig_CA_CN.m` to rerun the full 81-by-81 scan.
- **Figs. 2–7** recompute the equilibrium branches and plot the archived
  periodic-orbit envelopes. The default publication setting draws the
  envelopes in Figs. 4, 6, and 7.
- **Fig. 8** computes the outcome grid and example trajectories, with
  time-step sensitivity checks near outcome boundaries and unresolved
  grid points.
- **Fig. 9** compares the two switching mechanisms using matched initial
  aggregate coverage, infection prevalence, and perceived risk.
  The precomputed periodic-orbit seed and period are used to reconstruct
  the reference orbit, with checks of orbit closure, Floquet stability,
  and convergence from initial state B.

| Manuscript figures | Output directory | PDF file stem |
| --- | --- | --- |
| Fig. 1 | `generated_figures/CA_CN` | `CA_CN_heatmaps` |
| Figs. 2–5 | `generated_figures/alpha_p` | `beta_R_2x2_with_matcont_envelope`, `beta_F_2x2_with_matcont_envelope`, `beta_I_2x2_with_matcont_envelope`, `beta_Phi_2x2_with_matcont_envelope` |
| Fig. 6 | `generated_figures/D` | `beta_D_compare_I_Phi_2x2` |
| Fig. 7 | `generated_figures/BC` | `beta_BC_compare_I_Phi_2x2` |
| Fig. 8 | `generated_figures/B0` | `B0_effects` |
| Fig. 9 | `generated_figures/switching` | `switching_mechanisms` |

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
reuses the stored Hopf branches and recomputes branches initialized near
candidate boundary-cycle bifurcations. Set `reuseStage1 = false` to
recompute both stages. Full cost scans and continuation runs take longer
than plotting saved data.

The plotting scripts use the stored stability flags. The continuation
scripts require the trivial Floquet multiplier to be within `1e-3` of
unity and the largest nontrivial multiplier modulus to be below
`1 + 1e-6` for numerical classification as stable. Nontrivial multipliers
close to the unit circle are near-critical. Some Fig. 7 branches terminate
at continuation limits or numerical stopping conditions. The plotted
ranges correspond to the computed portions of the branches.

If model parameters are changed, recompute the corresponding cost scan
or periodic-orbit data before plotting. The reference orbit in Fig. 9
is specific to the supplied parameter set.

## Source data for Figs. 8 and 9

Source data for Figs. 8 and 9 are written to `source_data/`.

| File | Contents |
| --- | --- |
| `Fig8_outcome_grid.csv` | One row per `(B0, xF0)` combination. Outcome codes are 1 for the endemic corner (1, 0), 2 for the disease-free corner (0, 1), and 0 for unresolved. Settling times and finer-step checks are included. |
| `Fig8_trajectories.csv` | The three infection and behavior trajectories, with the corresponding `B0` and `xF0` values. |
| `Fig8_data.mat` | Parameters, outcome grid, trajectories, and numerical validation returned by the function. |
| `Fig9_states.csv` | Initial states A and B and the Case I and Case II equilibrium points displayed in the figure. |
| `Fig9_cycle.csv` | One period of the Case II reference orbit. Fig. 9(a) repeats the infection series three times. |
| `Fig9_data.mat` | Parameters, initial states, equilibria, orbit, Floquet multipliers, and convergence checks returned by the function. |

Here `I` is total infection prevalence, `Phi` is aggregate protection
coverage, and `M` is perceived infection risk. The compartment columns
`InR`, `IaR`, `InF`, and `IaF` are fractions of the full population.
`xR`, `xF`, and `xF0` are fractions within the indicated behavioral class.

