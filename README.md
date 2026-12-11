# Risk-driven and conformity-driven behavior jointly constrain epidemic outcomes

## Reproduce the manuscript figures

Run the following commands from the repository directory in MATLAB R2024a.

```matlab
Fig_CA_CN
Plot_Fig2_5
Plot_Fig6
Plot_Fig7
Plot_Fig8(true)
Plot_Fig9(true)
```

- **Fig. 1** uses the saved cost-scan data by default. The scan starts from
  `xR(0) = xF(0) = 0.55`, `I(0) = 0.08`, and `M(0) = 0.10` at every cost pair.
  Set `recompute = true` in `Fig_CA_CN.m` to rerun the full 81-by-81 scan.
- **Figs. 2–7** recompute the equilibrium branches and plot the archived
  periodic-orbit envelopes. The default publication setting draws the
  envelopes in Figs. 4, 6, and 7.
- **Figs. 8 and 9** compute and export the figures and source data when
  called with `true`. Calling `[fig,D] = Plot_Fig8()` or
  `[fig,D] = Plot_Fig9()` returns the figure and data without exporting files.
  Fig. 8 checks time-step sensitivity near outcome boundaries and unresolved
  grid points. Fig. 9 uses a precomputed periodic-orbit seed and period,
  with checks of orbit closure, Floquet stability, and convergence from
  initial state B.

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
or periodic-orbit data before plotting.

## Source data

Numerical data supporting the manuscript figures are provided in `source_data/`.
Generated figures and intermediate numerical results are provided in
`generated_figures/`.
