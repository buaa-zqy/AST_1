# State-dependent dynamic event-triggered attitude consensus control for multi-spacecraft systems under uncertainties and actuator constraints

This repository provides the MATLAB and Simulink models, simulation scripts, and numerical data for Section 4 of the paper. The study examines the tradeoff between attitude tracking accuracy and interspacecraft communication when spacecraft operate with partially degraded actuators.

The proposed controller combines Chebyshev neural network compensation, event-triggered sampled feedback, and a continuous robust term. Each follower refreshes its neighbor snapshot at local triggering instants. The threshold coefficient depends on the attitude and angular velocity consensus errors. The estimated rate of change of the triggering function regulates the decay rate of a dynamic internal variable.

## Repository contents

| Directory | Contents |
| --- | --- |
| [01_Simulation_Programs](01_Simulation_Programs/) | Four standalone MATLAB/Simulink packages, one per control method |
| [02_Paper_Data](02_Paper_Data/) | Excel workbooks for the figures, tables, and supporting data reported in the paper |
| [03_Experiment](03_Experiment/) | Experiment scripts, four model directories, and [results organized by manuscript section](03_Experiment/results/) |

## Inspect the reported results

Open [Table 2](02_Paper_Data/Tables/Table_02_Baseline_Performance.xlsx) for the baseline comparison or [Table 3](02_Paper_Data/Tables/Table_03_Monte_Carlo_Statistics.xlsx) for the Monte Carlo statistics. Both workbooks can be inspected without MATLAB.

To inspect both tables in MATLAB, start a clean session in the repository root. The `load` option reads the workbooks in `03_Experiment/results` without starting a simulation.

```matlab
cd('03_Experiment')
data = Experiment_Main('load');
disp(data.comparison.Table_02_Baseline_Performance.Summary)
disp(data.monteCarlo.Summary.MainSummary)
```

## Reproduce the simulations

The reference environment is **MATLAB R2024b, Simulink, and Stateflow** on 64-bit Windows. Parallel Computing Toolbox is optional. For AETC, the code uses `care` from Control System Toolbox when available and includes an alternative solver for the Riccati equation.

1. Download or clone the repository to a writable location. Extract the outer ZIP archive if applicable.
2. Set the MATLAB current folder to [03_Experiment](03_Experiment/) and close any open copies of the four models. Keep the individual method folders off the MATLAB search path.
3. Choose one command below. [Experiment_Main.m](03_Experiment/Experiment_Main.m) sets the common operating conditions and calls [Experiment_Tools.m](03_Experiment/Experiment_Tools.m) to run isolated copies of the models.

| MATLAB command | Scope |
| --- | --- |
| `Experiment_Main('selftest')` | Check the source files, random seeds, and sampled parameters |
| `Experiment_Main('replot')` | Redraw Figs. 3–11 from the current workbooks without rerunning the simulations |
| `Experiment_Main('baseline')` | Run all five baseline configurations for Sections 4.1–4.3 |
| `Experiment_Main('montecarlo')` | Run the paired Monte Carlo trials for Section 4.4 |
| `trial = Experiment_Main('replay','MC000002');` | Repeat one operating condition for all five configurations without replacing the saved results |
| `Experiment_Main()` | Run the complete study in Sections 4.1–4.4 |

Baseline and Monte Carlo runs replace the corresponding section folders in `03_Experiment/results` after validation. Replotting updates the PNG files. The reference workbooks in `02_Paper_Data` remain unchanged.

To run the Monte Carlo study serially, use `Experiment_Main('montecarlo','Workers',0)`. To resume an interrupted batch, set `folder` to the checkpoint directory printed at startup and run `Experiment_Main('resume','Batch',folder)`.

### Control methods and standalone models

The comparison uses four control methods. Two sampling frequencies for time-triggered control (TTC) give five configurations. To run a method independently, extract its ZIP file into a separate writable folder, open that folder in MATLAB, and run the corresponding command.

| Package | Control method | Standalone command |
| --- | --- | --- |
| [Proposed](01_Simulation_Programs/Proposed.zip) | Adaptive attitude consensus control with a state-dependent dynamic event-triggering mechanism | `Proposed_Main()` |
| [DEFTC](01_Simulation_Programs/DEFTC.zip) | Dynamic event-triggered fault-tolerant control following [Xie et al. (2024)](https://doi.org/10.1109/TAES.2024.3355381) | `DEFTC_Main()` |
| [AETC](01_Simulation_Programs/AETC.zip) | Adaptive event-triggered control adapted from Design I of [Li et al. (2021)](https://doi.org/10.1109/TAC.2020.3000819) | `AETC_Main()` |
| [TTC](01_Simulation_Programs/TTC.zip) | Time-triggered control following Eq. (31) in Case 1 of Xie et al. (2024) | `TTC_Main()` at 2.8 Hz |

For the 0.5 Hz configuration, run `TTC_Main(2,@(P) setfield(P,'TTC','f_c_Hz',0.5))` in the extracted TTC folder.

**Use `Experiment_Main('baseline')` to reproduce Table 2.** The standalone DEFTC reference case uses zero inertia perturbation. The experiment driver applies the same nonzero inertia perturbations to all five configurations.

## Reference results

### Baseline comparison

The 360 s simulation includes one dynamic leader (L) and four followers (F1–F4). Only F1 receives the leader state directly. All configurations use the same communication topology, initial states, leader reference trajectory, inertia perturbations, losses of actuator effectiveness, bias faults, input saturation limits, and external disturbances.

Attitude is expressed in modified Rodrigues parameters (MRPs). The attitude and angular velocity mean absolute errors (MAEs) measure deviations from the leader. Each MAE averages the absolute component errors across three axes and four followers over the final 30 s (330–360 s). Update counts sum the individual follower updates over the full simulation and exclude initialization.

| Configuration | Attitude MAE | Angular velocity MAE (rad/s) | Convergence time (s) | Updates |
| --- | ---: | ---: | ---: | ---: |
| Proposed | 0.001948 | 0.001109 | 42.46 | 670 |
| DEFTC | 0.004949 | 0.006709 | — | 1,974 |
| AETC | 0.003596 | 0.000284 | 204.63 | 3,696 |
| TTC (2.8 Hz) | 0.001558 | 0.001040 | 35.03 | 4,028 |
| TTC (0.5 Hz) | 0.113386 | 0.029365 | — | 716 |

Convergence requires the attitude and angular velocity tracking error norms of every follower to remain at or below 0.01 and 0.01 rad/s, respectively, through the end of the simulation. A dash indicates that the criterion was unmet.

### Monte Carlo robustness evaluation

The experiment uses the base seed `20261017` to generate 30 randomized operating conditions. All five configurations share each condition, yielding 150 simulation runs. Table 3 excludes the five additional center runs. The proposed method yields a mean attitude MAE of 0.001919 with a sample standard deviation of 0.000209 and a mean update count of 703.2.

![Figure 11. Attitude tracking MAE over the final 30 s versus cumulative update count for the five configurations.](03_Experiment/results/4.4/Figure_11_Updates_vs_Attitude_MAE.png)

**Figure 11.** Each point represents one configuration under one randomized operating condition. The proposed method achieves a lower attitude MAE with fewer updates than both DEFTC and AETC in all 30 conditions.

## Guide to the paper data

The figure numbers below link to the plotted data. The corresponding PNG files are in [Section 4.2](03_Experiment/results/4.2/), [Section 4.3](03_Experiment/results/4.3/), and [Section 4.4](03_Experiment/results/4.4/).

| Section | Figures and tables | Supporting data |
| --- | --- | --- |
| 4.1 Simulation system and parameter settings | [Fig. 2 · Directed communication topology](02_Paper_Data/Supporting_Data/Common_Environment_and_Numerics.xlsx) (`Topology` sheet)<br>[Table 1 · Controller and triggering parameters](02_Paper_Data/Tables/Table_01_Controller_and_Triggering_Parameters.xlsx) | [Common operating conditions and numerical settings](02_Paper_Data/Supporting_Data/Common_Environment_and_Numerics.xlsx)<br>[Comparison method parameters](02_Paper_Data/Supporting_Data/Comparison_Method_Parameters.xlsx) |
| 4.2 Simulation performance of the proposed method | [Fig. 3 · MRP attitude tracking errors](02_Paper_Data/Figures/Figure_03_MRP_Attitude_Tracking_Errors.xlsx)<br>[Fig. 4 · Angular velocity tracking errors](02_Paper_Data/Figures/Figure_04_Angular_Velocity_Tracking_Errors.xlsx)<br>[Fig. 5 · Saturated control torques](02_Paper_Data/Figures/Figure_05_Saturated_Control_Torques.xlsx)<br>[Fig. 6 · Triggering times](02_Paper_Data/Figures/Figure_06_Triggering_Times.xlsx) | The `EventTimes` sheet for Fig. 6 lists 168, 207, 194, and 101 updates for F1–F4, respectively. |
| 4.3 Comparison of control methods | [Fig. 7 · Group-average MRP attitude tracking error norm](02_Paper_Data/Figures/Figure_07_Group_MRP_Error_Norm.xlsx)<br>[Fig. 8 · Group-average angular velocity tracking error norm](02_Paper_Data/Figures/Figure_08_Group_Angular_Velocity_Error_Norm.xlsx)<br>[Fig. 9 · Cumulative update counts](02_Paper_Data/Figures/Figure_09_Cumulative_Updates.xlsx)<br>[Table 2 · Baseline performance](02_Paper_Data/Tables/Table_02_Baseline_Performance.xlsx) | [Follower update counts, times, and intervals](02_Paper_Data/Supporting_Data/Follower_Updates.xlsx) |
| 4.4 Monte Carlo robustness evaluation | [Fig. 10 · Attitude MAE distributions](02_Paper_Data/Figures/Figure_10_Attitude_MAE_Box_Plots.xlsx)<br>[Fig. 11 · Update counts and attitude MAE](02_Paper_Data/Figures/Figure_11_Updates_vs_Attitude_MAE.xlsx)<br>[Table 3 · Monte Carlo statistics](02_Paper_Data/Tables/Table_03_Monte_Carlo_Statistics.xlsx) | [Operating conditions, random factors, and individual trial results](02_Paper_Data/Supporting_Data/Monte_Carlo_Trials_and_Samples.xlsx) |

- **Tracking errors.** Figs. 7 and 8 show group-average tracking error norms. The scripts use the full solver logs to compute the componentwise MAEs in Tables 2 and 3. The figure workbooks contain sampled curves.
- **Saturation.** Table 2 reports the any-axis saturation fraction averaged over four followers. Table 3 reports the mean channel saturation fraction across all 12 control channels and 30 randomized conditions.
- **Monte Carlo data.** Use the `Samples` sheet to reconstruct Fig. 10, whose whiskers extend to the sample minimum and maximum. For paired comparisons, match `ScenarioID` and `MethodID` across `TrialMetrics`, `LongData`, and `ScatterPoints`.
