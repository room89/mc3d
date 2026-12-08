# Stage 9b: remaining acceptance work

Physical acceptance is **not complete**. Software tests, synthetic coverage
screens and completed solver executions are separate evidence. Original gates
and the full PHYSICS_PLAN.md scope remain in force.

## Current evidence

- The primary Alsmeyer PDF is available. Its hash and both committed primary
  digitizations were reverified during pilot preparation. Source acquisition is
  no longer a blocker. Digitization uncertainty, scan deformation and matched-
  condition comparison remain unqualified; pointwise interval overlap is not
  experimental acceptance. See [primary evidence](EXPERIMENT_SOURCE_COMPARISON.md).
- #70–77 are merged. The fixed-coordinate arithmetic estimator and conservative
  band passed prescribed synthetic screens. Those results do not qualify
  physical noise, stationarity, intrinsic shock shape or gradient thickness.
- Historical fixed-coordinate profiles show appreciable run variation and a
  mean-front offset. Reservoir input checks and isolated flux checks found no
  gross normalization error at their tested precision. Three-seed historical
  C/E differences do not establish time-step convergence.
- The [independent C/E pilot](TIMESTEP_PILOT.md#completed-pilot-results)
  completed all 12 runs. The analysis verified 2,187 file hashes, and a second
  extraction from the original outputs reproduced the report. Run-to-run variation
  and half-profile changes leave time-step convergence unresolved.
- The matched 40-experimental-mean-free-path matrix has completed short runs.
  The long MC3D C160, MC3D C320 and SPARTA C runs have 1024 verified matching windows
  in the [matrix report](ALSMEYER_MATRIX_RESULTS.md).
  The completed uniform controls showed outlet excursions in both solvers
  over 256 matched windows per run. The original window plateau criterion,
  gradient thickness and numerical convergence remain open.
- The reduced-time-step E run has 1024 verified windows and a complete
  conservation ledger. Its width and density profile are close to C160 at this
  exposure. The length contrast with F also reached 1024 windows. The per-window
  outlet threshold remains exceeded, and its exceedance count depends on the
  position and width of the outlet strip.
- Three complete runs at each axial resolution now share one MC3D build.
  The density profile comparison and the independent SPARTA comparison are
  recorded in the [matrix report](ALSMEYER_MATRIX_RESULTS.md). The gradient
  thickness remains below the Figure 2 scatter range with the length-scale
  allowance for both solvers.
  One long same-build transverse contrast completed for G. The outlet
  density passed the original per-window threshold in all 1024 windows.
  The block intervals for gradient thickness remained below Figure 2.
  The long same-build axial contrast with F also completed. It did not
  reduce outlet exceedances for strips of equal physical width, and
  its gradient intervals remained below that range. Applying the separately
  reported reciprocal-thickness accuracy to the digitized Figure 2 range
  yields overlap with the C160, G and F block intervals. The wide-domain
  800/1600-cell contrast is complete for one seed. Its 10–90% width changed
  by +0.011%. At the 45 Figure 3 points the density RMS difference between
  grids was 0.024% of the jump. The RMS difference from the experiment was
  0.954% and 0.957% respectively. The G800 transport time-step contrast
  also completed for one seed. Halving the transport Courant number
  changed the 10–90% width by +0.0074%. Both runs passed the outlet
  plateau threshold in all 1024 windows. The RMS difference from the
  Figure 3 experiment changed from 0.954% to 0.936% of the jump.
  Independent long repeats in the wide domain remain open.

## Required next decisions and evidence

1. Design a prospective comparison with a justified uncertainty procedure,
   sample size and stopping rule. Do not tune on confirmation results. Resolve
   the relationship between fixed-frame profiles and the intrinsic thickness
   required by experimental validation; the density band alone is insufficient.
2. Establish stationarity and grid, time, population and domain convergence,
   followed by inter-code and primary-experiment comparisons in matched conditions.
   Preserve numerical, statistical and experimental uncertainties separately.
   Complete the time-step and domain contrasts and the independent repeats.
3. After stage 9, complete the isothermal wedge and dynamic-wall checks in
   stages 10–11 and the final limitations/reproducibility report. They remain
   required for the user's full physical acceptance objective.

Apply the current user-approved load limits to prepared launches. Inspect
the solver and output manifests before resuming interrupted work.

## Evidence and provenance

Negative estimator results and historical investigation remain in the
[original PR snapshot](https://github.com/room89/mc3d/tree/2c58c95701e45c7e3b196e7e86c441fc8496b594/validation/stage9b).
See [archive and file disposition](PR59_ARCHIVE.md). Historical estimates are not
fresh confirmation samples. No live progress counters are recorded here.
