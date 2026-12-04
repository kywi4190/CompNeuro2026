# Predictive Map Adaptation After Direction Reversal

Brice Gillespie and Kyle Wilson — APPM 4370: Computational Neuroscience, Fall 2026.

This project investigates how learning rate and prediction horizon affect successor representation (SR) adaptation after a change in movement direction. It is based on Stachenfeld et al. (2017), [The hippocampus as a predictive map](https://doi.org/10.1038/nn.4650).

## Running the code

Open the project folder in MATLAB (R2025a or newer) and run the following scripts in order:

```matlab
run_deterministic
run_sampled
validate_model
analyze_results
fig1_place_fields
fig2_barrier
fig3_reversal
fig4_deterministic
fig5_sampled
```

Simulation results and summary tables are saved in `results/`. Figures are exported as PDFs.
