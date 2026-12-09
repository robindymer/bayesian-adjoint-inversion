# Bayesian adjoint-based inversion of rate-and-state friction

Reproducibility repository for the report *Bayesian inference of frictional parameters from seismograms*,
PhD course *Computational and Bayesian Inverse Problems* (Linköping University, 2026).

The direct-effect friction parameter a(x) on a fractal fault (2D antiplane shear) is inverted from
synthetic seismic velocity recordings. The posterior is sampled with Laplace-preconditioned pCN, MALA and
HMC that use adjoint gradients and exact Hessian-vector products. There are three experiments:

1. **Inverse crime:** the data are generated and inverted on the same grid (m = 36, m_p = 26).
2. **High-resolution data:** the data are generated with m = 1001 and inverted with m = 151, m_p = 26.
3. **Calibrated high-resolution posterior:** the same data, inverted with m = m_p = 201.

## Repository layout

| Path | Contents |
|---|---|
| `adjoint_rate_state_inversion/` | MATLAB SBP forward, adjoint and second-order solver of Stiernström et al. (2024), with `sbplib`. It has its own `README.md`. We extended it with regularization, noise and Hessian-vector products. |
| `bayes/` | MATLAB code for the Bayesian part: problem setup, prior, posterior, samplers (`pcn.m`, `mala.m`, `hmc.m`), run scripts and tests. |
| `bayes/python/` | Python post-processing: MCMC diagnostics, calibration and figures. |
| `bayes/results/` | Saved MAP estimates, Hessians and chains (`.mat`). Figures go to `bayes/results/figures/`. |
| `bayes/logs_auto/` | Logs of the m = 126 and m = 201 runs. |
| `scripts/` | SLURM batch scripts (UPPMAX) for the long runs. |
| `bayes/python/course_code/` | `samplers.py` (rank-normalized R-hat, ESS), `priors.py` and `solvers.py` from the course code by Jan Glaubitz, MIT License (see `LICENSE` there). |

The files `bayes/tv_prior.m`, `bayes/gsbl_map.m`, `bayes/gsbl_gibbs.m` and `bayes/python/hierarchical_prior.py`
belong to a separate prior study (TV and hierarchical priors) that is not part of the report.

## Requirements and setup

* **MATLAB** R2025b was used. The L-BFGS baseline (`fmincon`) needs the Optimization Toolbox. The rest is
  plain MATLAB.
* **Python** 3.12 with numpy 2.4, scipy 1.17 and matplotlib 3.10. No other packages are needed.

  ```bash
  python3 -m venv ~/.venv
  ~/.venv/bin/pip install numpy scipy matplotlib
  ```

* **Working directories.** The `bayes/*.m` scripts find the solver from their own location. Some scripts
  (`add_noise.m`, `plot_noisy_signal.m`) use relative paths, so run all of them **from `bayes/`**:

  ```bash
  cd bayes
  matlab -batch "seed=2; start='laplace'; run_laplace_pcn"
  ```

  Run the solver script `fractal_fault_generate_data.m` from `adjoint_rate_state_inversion/`. Run the Python scripts from `bayes/python/`.
* **Parameters.** The MATLAB run scripts read their parameters from workspace variables that are set
  before the call: `matlab -batch "var1=...; var2=...; script"`. The header comment of each script lists
  its parameters and their defaults. Each chain runs in its own MATLAB process. We used
  `maxNumCompThreads(1)` for the m = 36 chains and 2 threads for the m = 151 and m = 201 chains.
* **Precomputed results.** All chains, MAP files and Hessians used in the report are in `bayes/results/`.
  The Python steps below therefore run without MATLAB. Only the m = 1001 data (about 0.4 GB) are not in
  git (see below).

## Synthetic data

**Inverse crime (m = 36).** No data files are needed. `setup_bayes_problem(m, m_p, eta, seed)` runs a
forward solve with the true a(x) on the inversion grid. It then adds iid noise N(0, sigma^2), with
sigma = eta * max|v|, at the solver's output times (eta = 0.02, noise seed 1).

**High-resolution data (m = 1001).** These data are not in git (`.gitignore`). To regenerate them:

```bash
cd adjoint_rate_state_inversion
matlab -batch "fractal_fault_generate_data"   # parameter set +pars/rsFriction2DFractalFaultForward.m (m = m_p = 1001, T = 6 s)
                                              # -> mat/fractal_fault_m1001_mp1001/receiverData.mat
cd ../bayes
matlab -batch "add_noise"                     # eta = 0.02, dt_d = 0.01 s, seed 1
                                              # -> mat/fractal_fault_m1001_mp1001/receiverData_noisy_eta0.02.mat
matlab -batch "plot_noisy_signal"             # optional visual check
```

`add_noise.m` samples the clean recordings at dt_d = 0.01 s and adds iid N(0, sigma0^2) noise with
sigma0 = eta * max|v|. It stores the noisy samples as splines in the same format. To use another noise
level, edit `eta` in `add_noise.m`. `setup_highres_problem.m` reads both the clean and the noisy files.

## Workflow

The commands are given in run order. Paths are relative to `bayes/` for MATLAB and to `bayes/python/`
for Python.

### 0. Verification (Sec. 3.3 of the report)

```bash
matlab -batch "check_posterior"          # likelihood scale, prior check, finite-difference gradient check of U
matlab -batch "test_pcn_gaussian"        # pCN and H-pCN on an exactly known Gaussian posterior
matlab -batch "test_mala_hmc_gaussian"   # MALA and HMC on the same posterior
```

### 1. Prior and problem figures

```bash
python smoothness_prior.py   # prior samples for gamma = 1e-2, 1e-3, 1e-4 (prior_samples.png)
cd ../../adjoint_rate_state_inversion
matlab -batch "addSubpaths; run('../bayes/results/figures/fault/plot_fault_domain.m')"   # fault domain figure
```

### 2. Inverse crime (m = 36, m_p = 26)

```bash
# Laplace approximation: Hessian at a_true and a_MAP from one Newton step -> results/hessian_m36_eta0.02.mat
matlab -batch "hessianOnly=true; run_laplace_pcn"

# H-pCN: 4 chains, s = 1, 1000 iterations, overdispersed Laplace starts -> results/hpcn_m36_eta0.02_s1_laplace_seed{1..4}.mat
for s in 1 2 3 4; do
  matlab -batch "maxNumCompThreads(1); seed=$s; start='laplace'; s=1; nIter=1000; run_laplace_pcn" &
done; wait

# H-MALA and H-HMC: 4 chains each (as in scripts/laplace_comparison.sh)
#   -> results/mala_laplace_m36_eta0.02_laplace_seed*.mat, results/hmc_laplace_m36_eta0.02_L5_laplace_seed*.mat
for s in 1 2 3 4; do
  matlab -batch "maxNumCompThreads(1); seed=$s; start='laplace'; nIter=500; nAdapt=50; run_laplace_mala" &
  matlab -batch "maxNumCompThreads(1); seed=$s; start='laplace'; nIter=100; nLeap=5; nAdapt=20; eps0=0.3; run_laplace_hmc" &
done; wait

# Deterministic baseline with H1-seminorm (Tikhonov) regularization. This step needs the H-pCN seed-1 file, which holds the noise.
#   -> adjoint_rate_state_inversion/mat/inversion/rough_{lbfgs_maxiter200,newton-tr_maxiter150}_m36_mp26_velocity_synth_eta002_vals_a00135_tikhonov-grad_beta3e+00_anchor.mat
matlab -batch "run_deterministic_noisy"
matlab -batch "optRoutine='newton-tr'; maxIter=150; run_deterministic_noisy"
```

Post-processing (the second argument of `diagnostic.py` is the burn-in, set to `nAdapt`):

```bash
python diagnostic.py "../results/hpcn_m36_eta0.02_s1_laplace_seed*.mat"
python diagnostic.py "../results/mala_laplace_m36_eta0.02_laplace_seed[1-4].mat" 50
python diagnostic.py "../results/hmc_laplace_m36_eta0.02_L5_laplace_seed[1-4].mat" 20
python spectrum.py           # writes to bayes/results/figures/
```

MAP figure: export the iterates of the two `..._anchor.mat` files above to
`bayes/results/map_inverse_crime_{lbfgs,newton}.mat` with the MATLAB lines in the header of
`bayes/python/plot_map_inverse_crime.py`, then run `python plot_map_inverse_crime.py`.

### 3. High-resolution data (m = 151, m_p = 26)

This step needs the m = 1001 data (see above).

```bash
# MAP by trust-region Newton-CG, noise inflation kappa by the discrepancy principle, and the full Hessian
#   -> results/highres_map_m151_mp26_eta0.02.mat (if it stops early: add resume=true)
matlab -batch "maxNumCompThreads(8); m=151; m_p=26; maxIter=150; run_highres_map"

# Chains, 4 each (seeds 1-4). The chains in the report ran on 2 threads each and were stopped by hand
# after about 46 h. Their lengths were 2690-2790 (H-pCN), 1320-1420 (MALA) and 260-275 (HMC) iterations.
for s in 1 2 3 4; do
  matlab -batch "maxNumCompThreads(2); m=151; m_p=26; seed=$s; s=0.5; nAdapt=200; nIter=2800; run_highres_hpcn" &
  matlab -batch "maxNumCompThreads(2); m=151; m_p=26; seed=$s; nAdapt=100; nIter=1400; run_highres_mala" &
  matlab -batch "maxNumCompThreads(2); m=151; m_p=26; seed=$s; nLeap=5; nAdapt=40; nIter=270; run_highres_hmc" &
done; wait
```

The SLURM versions are `scripts/highres_map.sh`, `highres_{hpcn,mala,hmc}.sh` and `highres_submit.sh`. Their
defaults (s = 1, shorter chains) are those of a first run, not of the chains in the report.

Post-processing:

```bash
python diagnostic.py "../results/hpcn_highres_m151_mp26_eta0.02_s0.5_seed*.mat" 200
python diagnostic.py "../results/mala_highres_m151_mp26_eta0.02_seed*.mat" 100
python diagnostic.py "../results/hmc_highres_m151_mp26_eta0.02_L5_seed*.mat" 40
python spectrum.py ../results/highres_map_m151_mp26_eta0.02.mat
python evaluate_posterior.py ../results/highres_map_m151_mp26_eta0.02.mat "../results/mala_highres_m151_mp26_eta0.02_seed*.mat"
```

### 4. Approximation error and the calibrated posterior (m = m_p = 201)

```bash
# Approximation error of a_true against the clean m = 1001 data (ratios in Sec. 4.3)
matlab -batch "ms=126; m_p=26; discretization_error"                                   # -> discretization_error_mp26.mat
matlab -batch "ms=251; m_p=126; outName='discretization_error_m251_mp126.mat'; discretization_error"
for M in 101 126 151; do matlab -batch "ms=$M; m_p=$M; discretization_error"; done      # -> discretization_error_mp<M>.mat
for M in 201 251; do matlab -batch "ms=$M; m_p=$M; outName='discretization_error_m${M}_mp${M}.mat'; discretization_error"; done

# m = m_p = 126: MAP in whitened coordinates, warm-started from the m = 151 MAP (used as warm start for m = 201)
matlab -batch "maxNumCompThreads(6); m=126; m_p=126; whiten=true; noHessian=true; warmFile='results/highres_map_m151_mp26_eta0.02.mat'; run_highres_map"
#   optional, full Hessian for the low-rank check: hessian_columns with cols=1:42, 43:84, 85:126, then combine_hessian
#   matlab -batch "mapFile='results/highres_map_m126_mp126_eta0.02.mat'; cols=1:42; hessian_columns"
#   matlab -batch "mapFile='results/highres_map_m126_mp126_eta0.02.mat'; combine_hessian"

# m = m_p = 201: MAP (whitened, warm start from m = 126, kappa0 = 1.4) -> results/highres_map_m201_mp201_eta0.02.mat
matlab -batch "maxNumCompThreads(4); m=201; m_p=201; whiten=true; noHessian=true; inflation0=1.4; warmFile='results/highres_map_m126_mp126_eta0.02.mat'; run_highres_map"

# Low-rank Hessian, r = 120 randomized directions, the products split over 3 processes
F='results/highres_map_m201_mp201_eta0.02.mat'
matlab -batch "mapFile='$F'; step='directions'; r=120; lowrank_hessian"
for c in 1:40 41:80 81:120; do
  matlab -batch "maxNumCompThreads(2); mapFile='$F'; dirFile='results/highres_map_m201_mp201_eta0.02_dirs.mat'; cols=$c; hessian_columns" &
done; wait
matlab -batch "mapFile='$F'; step='combine'; lowrank_hessian"

# 4 H-MALA chains, 300 iterations of which 50 adapt the step (one chain was stopped at 170)
for s in 1 2 3 4; do
  matlab -batch "maxNumCompThreads(2); m=201; m_p=201; seed=$s; nIter=300; nAdapt=50; run_highres_mala" &
done; wait
```

The MAP runs at m_p = 126 and 201 were stopped by hand once U decreased by about 1 per step, and kappa was
set to the fixed point M(a_MAP)/M_noise = 1.244 (see `bayes/logs_auto/map_m*.log` and the comments
`resume`, `inflation0`, `uTol` in `run_highres_map.m`). Rerunning the MAP therefore gives a slightly
different MAP and kappa.

Post-processing:

```bash
python diagnostic.py "../results/mala_highres_m201_mp201_eta0.02_seed*.mat" 50
python evaluate_posterior.py ../results/highres_map_m201_mp201_eta0.02.mat "../results/mala_highres_m201_mp201_eta0.02_seed*.mat"
mkdir -p ../../adjoint_rate_state_inversion/assets/bayes && python plot_final_results.py
```

`plot_final_results.py` also reads `highres_map_m201_mp201_eta0.02_{tv,gsbl}.mat` from the prior study.
Both files are in `bayes/results/`.

### 5. PDE run times

```bash
matlab -batch "time_solves"   # run alone on the machine; needs hessian_m36_eta0.02.mat and the m151 and m201 MAP files
```

## Figures and tables in the report

The report figures are the files listed below. Script
paths are relative to the repository root. All `diagnostic.py` outputs go to `bayes/results/figures/`. All report figures use the common style and sizes of `bayes/python/report_style.py`.

| Report item | Script | Output file |
|---|---|---|
| (Removed from report) Fig. `fractal_fault_domain` | `bayes/results/figures/fault/plot_fault_domain.m` | `bayes/results/figures/fault/fractal_fault_domain.png` |
| Fig. `prior_samples` | `bayes/python/smoothness_prior.py` | `bayes/results/figures/prior_samples.png` |
| Fig. `spectrum_preconditioning` (a) | `bayes/python/spectrum.py` (no argument) | `bayes/results/figures/spectrum_preconditioning.png` |
| Fig. `spectrum_preconditioning` (b) | `bayes/python/spectrum.py ../results/highres_map_m151_mp26_eta0.02.mat` | `bayes/results/figures/spectrum_preconditioning_highres_map_m151_mp26_eta0.02.png` |
| Table `pde_runtimes` | `bayes/time_solves.m` (all three rows, m = 36, 151 and 201, from one run; median of three repetitions) | printed, and `bayes/results/solve_times.mat` |
| L-BFGS vs. trust-region numbers in Sec. 4.1 (former Fig. `inverse_crime_map`, not in the final report) | `bayes/run_deterministic_noisy.m` (lbfgs; newton-tr), then the iterates exported to `bayes/results/map_inverse_crime_{lbfgs,newton}.mat` (see the header of the script) and `bayes/python/plot_map_inverse_crime.py` | `bayes/results/figures/map_inverse_crime.png` |
| Table `mcmc` | `bayes/python/diagnostic.py` on the three m = 36 chain sets (Sec. 2) | printed (see note) |
| Figs. `inverse_crime_posterior`, `inverse_crime_qoi`; std vs Laplace numbers in Sec. 4.1 | `diagnostic.py "../results/hpcn_m36_eta0.02_s1_laplace_seed*.mat"` | `{posterior_a,std_laplace,p_vw,vw_edges}_hpcn_m36_eta0.02_s1_laplace.png` |
| Sampler costs in Sec. 4.2 text (former Table `mcmc_highres`, not in the final report) | `bayes/python/diagnostic.py` on the three m = 151 chain sets (Sec. 3) | printed (see note) |
| Std, P(a<b) and transition numbers in Sec. 4.2 (the posterior is the left panel of `calibrated_bands`) | `diagnostic.py "../results/mala_highres_m151_mp26_eta0.02_seed*.mat" 100` | `{posterior_a,std_laplace,p_vw,vw_edges}_mala_highres_m151_mp26_eta0.02.png` |
| Approximation-error ratios (Sec. 4.3 text) | `bayes/discretization_error.m` (Sec. 4) | printed, and `bayes/results/discretization_error_*.mat` (`res(:,2)`) |
| Table `calibration` | `bayes/python/evaluate_posterior.py` (m151 and m201 calls, Secs. 3–4) | printed |
| Fig. `calibrated_bands` | `bayes/python/plot_final_results.py` | `adjoint_rate_state_inversion/assets/bayes/final_bands_row.png` (renamed to `bands_m201.png`) |
| Std, P(a<b) and transition numbers in Sec. 4.3 | `diagnostic.py "../results/mala_highres_m201_mp201_eta0.02_seed*.mat" 50` | `{std_laplace,p_vw,vw_edges}_mala_highres_m201_mp201_eta0.02.png` |
| Trace plots (former Fig. `traces`, not in the final report) | `bayes/python/plot_traces.py` (run from `bayes/python`) | `bayes/results/figures/traces.png` |
| Verification numbers (Sec. 3.3) | `bayes/check_posterior.m`, `bayes/test_pcn_gaussian.m`, `bayes/test_mala_hmc_gaussian.m`, and `diagnostic.py` for H-pCN | printed |
| Low-rank check at m_p = 126 (r = 80 against the full Hessian, std ratio in [0.99, 1.11], Sec. 4.3 text) | TODO: no script found. Presumably `lowrank_hessian.m` with `r=80` on the m126 MAP file, compared with the full Hessian from `combine_hessian.m` | – |
| Table `sensitivity` (Sec. 4.3) | `bayes/run_highres_map.m` at m = m_p = 201 with gamma halved/doubled and eta = 0.01, 0.04 (logs in `bayes/logs_auto/sens_*.log`, results `bayes/results/highres_map_m201_mp201_eta*_g*.mat`), coverage as for Table `calibration`; inverse-crime comparison in the text: `bayes/sensitivity_inverse_crime.m` | printed, and `bayes/results/sensitivity_inverse_crime.mat` |

Notes on the MCMC tables. `diagnostic.py` prints R-hat and ESS for U and for each node, and the
acceptance rate of each chain. The *Acc.* column is the mean of the four chain rates. The *Iter.* column
is the length of the shortest chain after burn-in. *Solves* counts PDE solves per chain: 1 per iteration
for pCN, 2 for MALA and 2L for HMC. *Cost* = 4 × Solves / ESS. We computed it by hand, because the line
"Forward solves per effective sample" in `diagnostic.py` counts iterations, not solves.

## Run times

* m = 36: one forward solve takes about 6 s (Table `pde_runtimes`). A 1000-iteration H-pCN chain takes about 3.5 h on one core.
* m = 151, m_p = 26: one forward solve takes about 37 s (Table `pde_runtimes`). The MAP with its Hessian ran as an 8-core
  job with a 48 h limit (`scripts/highres_map.sh`). Each chain took about 43–47 h on 2 threads.
* m = m_p = 201: one forward solve takes about 57 s with MATLAB's default threads (Table `pde_runtimes`), and one MALA
  iteration about 3 min on 2 threads. A MALA chain took 9–18 h. The 120 Hessian-vector products took about 1.6 h, split over
  3 processes with 2 threads each.
* m = 1001 data generation: TODO, the run time was not recorded.

## Other files

* `bayes/run_pcn.m`, `run_mala.m`, `run_hmc.m`, `bayes/run_chains.sh` and `scripts/sampler_comparison.sh`
  run prior-preconditioned samplers started from prior draws. These are the unpreconditioned runs mentioned
  in Sec. 3.2 of the report. `run_chains.sh hpcn` runs `run_laplace_pcn.m`.
* `bayes/python/diagnostic_reference.py`, `gaussian_minimal.py`, `gaussian_prior.py` and `bayes/python/docs/`
  are earlier exploratory scripts.
* The optimizer option `'newton-cg-ls'` in `+adjopt/optimize_general.m` needs external code (M. Heinkenschloss)
  that is not included. It is not used in the report.
