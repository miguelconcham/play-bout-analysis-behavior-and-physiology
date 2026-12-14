# Play Bout Analysis — Behavior and Physiology

MATLAB and Python code for large-scale behavioral and neural time-series analysis. The methods below are grouped for a data-science read of the stack; paper-figure scripts follow later.

This repository contains **code only**. Experimental data are archived separately (see [Data availability](#data-availability)). Publication figures live in [`Paper figures/`](Paper%20figures/). **Which script to run for each analysis** (paper and extra) is in [`ANALYSES.md`](ANALYSES.md).

**GitHub:** [play-bout-analysis-behavior-and-physiology](https://github.com/miguelconcham/play-bout-analysis-behavior-and-physiology)

## Methods and tools

What this repository actually implements.

**Languages and environment**
- MATLAB (Statistics and Machine Learning, Signal Processing, Image Processing, Curve Fitting toolboxes)
- Python: Jupyter, NumPy, SciPy, PyTorch, [`ssm`](https://github.com/lindermanlab/ssm)
- CircStat and npy-matlab (`readNPY` / `writeNPY`)

**Neural networks**
- Convolutional autoencoder in PyTorch (`Conv1d` encoder, `ConvTranspose1d` decoder, MSE reconstruction)
- Training on variable-length multivariate sequences; saved embeddings and `autoencoder.pth`
- Notebook: `Figure 1/LDA analysis/Convolutional classification.ipynb`

**Generative / biophysical models**
- Leaky integrate-and-fire (LIF) networks with synaptic current, refractory period, and Poisson background vs oscillatory drive
- Shared vs independent oscillatory input; parameter grid over oscillation amplitude $A$ and background rate $R_{\mathrm{bg}}$
- Downstream metrics on simulated spikes: MVL, PPC, cycle PSTHs, coincidence-event phases
- Notebook: `Complementary figures/LIF neuron model.ipynb` (define → estimate grid → save → analyze)

**Machine learning**
- Linear discriminant analysis (LDA) for multi-class behavior classification — `Figure 1/Figure 1 LDA.m`
- Support vector machines (RBF `fitcsvm`; Classification Learner `SVM_model`) for play probability / play score from the 14 motion–USV features (HMM engaged vs unengaged) and for behavior from population rates — `Figure 1/HMM modeling/Load_HMM_outputs_and_analyze.m`, `Complementary figures/spike_train_parsing_phase_lock.m`
- UMAP embeddings of high-dimensional feature space — `run_umap`
- Hidden Markov models (sticky HMM with Gaussian emissions) — `Figure 1/HMM modeling/`
- Generalized linear models (binomial and Poisson) and unique $R^2$ with k-fold CV — `fitglm`, `cvpartition`
- Neighborhood component analysis (NCA) for feature weights — `fscnca`
- Linear mixed-effects models for nested observations — `fitlme`

**Statistics**
- Permutation tests and circular-shift / label shuffles
- Circular statistics: mean vector length, pairwise phase consistency (PPC), Rayleigh tests, von Mises mixtures, circular uniformization
- Fisher's exact test and chi-square on 2×2 lock counts; Wilcoxon signed-rank on paired autocorrelograms
- Mutual information between paired time series
- Hierarchical clustering and multidimensional scaling (MDS)
- Nonlinear curve fitting (exponential, sine)

**Time series and signal processing**
- FIR bandpass filtering, Hilbert envelopes, spectrograms
- Cross-correlation, kernel rate estimation, and spike-train autocorrelograms
- Firing-run detection (thresholded rate) with per-run phase/power and sine fits
- Event-aligned averages (PSTHs) and coincidence / surprise counts


## Repository structure

```
play bout analysis behavior and physiology/
├── ANALYSES.md                        # Catalog: analysis → script to run
├── Paper figures/                     # Figures 1–6 and Extended Data Figs. 1–10
├── Complementary figures/             # LIF, parsing, acute locking, stim/call PSTHs
│   ├── LIF neuron model.ipynb
│   ├── GENERATE_SPIKE_TRAIN_PARSING.m
│   ├── Estimate_spike_train_parsing.m
│   ├── Analyze_spike_train_parsing.m
│   ├── GENERATE_ACUTE_PHASE_LOCKING.m
│   ├── Estimate_acute_phase_locking.m
│   ├── Analyze_acute_phase_locking.m
│   ├── GENERATE_STIM_CALL_RESPONSES.m
│   ├── Estimate_stim_call_responses.m
│   ├── Group cross correlation/   # Pooled CCGs of the six lock-by-oscillation groups
│   ├── Extended_Fig_2_b_c_d_e_Bout_Composition.m  # Play-bout composition (Matias Mugnaini)
│   ├── Extended_Fig_2_f_Temporal_overlap.m        # Play-behavior overlap (Matias Mugnaini)
│   └── Extended_Fig_8_a_delta_per_behavior.m      # Delta power by behavior (Matias Mugnaini)
├── Synchronous spike artifacts/       # Synchronous-spike waveform and raw-LFP power checks
│   ├── GENERATE_SYNC_SPIKE_WAVEFORMS.m
│   ├── Estimate_sync_spike_waveforms.m
│   ├── Analyze_sync_spike_waveforms.m
│   ├── Plot_sync_spike_acg_and_waveforms.m  # Profile, autocorrelogram, spatial range
│   ├── sync_waveform_spatial_range.m   # Peak-to-peak versus distance from the peak channel
│   ├── pair_channel_distance.m         # Euclidean separation of two neurons on the probe
│   ├── normalized_acg_stack.m          # Normalized autocorrelograms and their mean CI
│   ├── spatial_range_stack.m           # Normalized inverted-U profiles and their mean CI
│   ├── template_spike_samples.m        # Caps spike samples inside play-bout windows
│   ├── read_npx_channel_geometry.m     # x,y in um from chann_map_PAG.mat
│   ├── GENERATE_SYNC_SPIKE_LFP_POWER.m
│   ├── compare_phase_matched_lfp.m    # Null: same-window LFP at the same delta phase
│   ├── lfp_phase_pool.m               # Bout-window samples, excluding +/- 10 ms of the event
│   ├── Estimate_sync_spike_lfp_power.m
│   ├── Analyze_sync_spike_lfp_power.m
│   ├── synchronous_play_pairs.m       # Shared play-bout pairs, 90% of each area
│   ├── summarize_sync_coverage.m      # How many neurons in each area were observed
│   ├── load_waveforms_from_continuous.m
│   ├── test_load_waveforms_from_continuous.m
│   ├── test_sync_event_statistics.m
│   └── Check_NPX_folders_and_load_waveforms.m
├── Custom functions/                  # Shared helpers (play_bout, kernel_rate, ppc, …)
├── manual traking/
│   └── manual_traking.m               # Click tracking for focal animal and partner
├── Figure 1/
│   ├── Figure 1 Play Bouts.m
│   ├── Figure 1 LDA.m
│   ├── Figure 1 HMM.m
│   ├── LDA analysis/              # Features + CNN autoencoder notebook
│   └── HMM modeling/
├── Figure 2/
│   ├── Figure 2.m                     # Main Figure 2 plotting
│   ├── Play partner.m                 # Partner comparison
│   ├── Reciprocity.m                  # Reciprocal vs non-reciprocal play
│   ├── Freq coupling.m
│   └── Supporting codes/
│       ├── Helper functions/
│       ├── Play and behavior PSTH/
│       ├── LFP spectra/
│       ├── Speed and peak frequency/
│       ├── Region gaussian centers/
│       ├── Coherence and phase lag/
│       ├── Delta episodes/
│       ├── Theta frequency coupling/
│       ├── Theta envelope/
│       └── Theta envelope statistics/
├── Figure 3/
│   ├── Figure 3a-e.m
│   ├── Figure 3g-h Activation Index.m
│   ├── Figure 3i cross correlogram.m
│   ├── Fig 3j.m
│   ├── Figure 3k Coincident events.m
│   ├── SuppFig4 ActivationIndex Example.m   # Activation-index example
│   └── Supporting codes/
├── Figure 4/
│   ├── Figure_4_Panels_abc_Extended_Fig_6_ab_v2.m
│   ├── Figure_4_Panels_abc_ExDatFig_9_abcd.m  # Neuron specificity (Matias Mugnaini)
│   └── Extended_Fig_6_c_v2.m
├── Figure 5/
│   ├── Figure_5_Panels_bd_v1.m
│   ├── Figure_5_Panel_e_v1.m
│   ├── Figure_5_Panel_e_v2.m          # Pounce decoder (Matias Mugnaini)
│   ├── Figure_5_Panel_f.m             # POA vs PWIA overlap (Matias Mugnaini)
│   └── Estimate_Fig_5_f_data_and_split_halve_reliability_ceiling.m
├── Figure 6/
│   ├── Figure 6 Basic MI.m
│   ├── Fig 6f.m
│   ├── Fig 6i.m
│   └── Supplementary codes/           # Two-animal scripts, including Extended Fig. 10
│       ├── Figure_6_e_Extended_Fig_10_a.m
│       ├── Extended_Fig_10_b_d.m
│       ├── Extended_Fig_10_c_alla_Kingsbury.m
│       ├── Extended_Fig_10_g_asymmetric_v2.m
│       ├── Extended_Fig_10_h_close_far.m
│       ├── Extended_Fig_10_h_rightmost_v4.m
│       ├── Extended_Fig_e_DURATION_control_v1.m
│       ├── Extended_Fig_e_USV_control_v1.m
│       └── Extended_Fig_e_Distance_Speed_control_v1.m
└── Data/                              # Local copies (not in git)
```

Run `add_repo_paths.m` once per MATLAB session so `Custom functions/`, `Complementary figures/`, and the GENERATE folders are on the path. CircStat (`circ_r`, `circ_mean`, `circ_cmtest`) and npy-matlab (`readNPY`) still need to be installed separately.

Panel letters below follow the revised manuscript. Figures 1–3 keep the same panels. Extended Data Figs. 1–10 are the revised supplementary figures, and their previews are in `Paper figures/`. Schematics, histology, and camera-rig drawings are not generated by these scripts. A panel with no matching script is marked —.

---

## Figure 1

<img src="Paper figures/Figure 1.png" alt="Figure 1" width="800">

**Panel table for the figure above (Figure 1).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Play-session schematic | — (illustration) | — |
| b | USV spectrogram, call rate, and partner speeds | `Figure 1/Figure 1 HMM.m` | `%% Fig1B Example call rate speed` |
| c | Motion–USV UMAP (play / bite / exploratory) | `Figure 1/Figure 1 LDA.m` | `%% Fig 1C` |
| d | Individual behaviors in the same UMAP | `Figure 1/Figure 1 LDA.m` | `%% plot clusters … FIGURE 1 D` |
| e | Behavior counts in vs outside the HMM high-activity state | `Figure 1/Figure 1 HMM.m` | `%% Fig 2E` (behavior-count bars) |
| f | Excess probability of staying in a playful state (~2.7 s) | `Figure 1/Figure 1 HMM.m` | `%% Fig 2F` |
| g | Play-bout definition | `Figure 1/Figure 1 Play Bouts.m` | `%% Fig 1G` |
| h | Play-bout duration distribution | `Figure 1/Figure 1 Play Bouts.m` | `%% Fig 1G` |

### Scripts

| Goal | Script |
|------|--------|
| Play-bout plots & fits | `Figure 1/Figure 1 Play Bouts.m` |
| LDA / UMAP figures | `Figure 1/Figure 1 LDA.m` |
| HMM example + summary panels | `Figure 1/Figure 1 HMM.m` |
| Build HMM inputs | `Figure 1/HMM modeling/CreateHMMFIiles.m` |
| Train CNN autoencoder (PyTorch) | `Figure 1/LDA analysis/Convolutional classification.ipynb` |
| Fit HMMs in Python | `Figure 1/HMM modeling/python hmm estimate.txt` |
| Manual tracking of both animals | `manual traking/manual_traking.m` |

`manual traking/manual_traking.m` writes the `traking_structure` `.mat` files. That output goes in `Data/Traking backups/`. Figure 1 and Figure 2 load those files from that folder.

HMM pipeline order: `Figure 1/HMM modeling/README.md`.

**MATLAB:** Statistics and Machine Learning Toolbox, Signal Processing Toolbox, Image Processing Toolbox; `readNPY` / `writeNPY`, `run_umap`, `play_bout`, `fit_exp_heaviside3` on the path.

---

## Figure 2

<img src="Paper figures/Figure 2.png" alt="Figure 2" width="800">

**Panel table for the figure above (Figure 2).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Session design (baseline and two partners) | — (illustration) | — |
| b | Probe track through PAG, DR, and SC | — (illustration) | — |
| c | Raw LFP and delta during a play bout | `Figure 2/Figure 2.m` | `%% 4`–`%% 6` (power, load LFP, filter) |
| d | Delta-power heatmap and mean PSTH at bout onset | `Figure 2/Figure 2.m` | `%% 3 (Fig 2d)` |
| e | Mean delta power at play-bout onset | `Figure 2/Figure 2.m` | `%% 12 (Fig 2e,f)` |
| f | Same as (e), aligned to non-play bouts | `Figure 2/Figure 2.m` | `%% 12 (Fig 2e,f)` |
| g | Unique $R^2$ for delta-power regressors | `Figure 2/Figure 2.m` | `%% 7 (Figre 2g)` |
| h | Delta power, reciprocal vs nonreciprocal play | `Figure 2/Reciprocity.m` | `%% 11 (Fig 2h)` |

Related analysis (not a main-figure panel): speed vs theta in `Figure 2/Figure 2.m` sections `%% 18`–`%% 21` and `Figure 2/Supporting codes/Speed and peak frequency/Analyze_speed_freq_relation.m`.

### Supporting codes

Use **`Figure 2/Supporting codes/`** to rebuild `.mat` files. Scripts sit in a theme folder (about 10–20 files each). Functions shared by more than one theme are in `Helper functions/`. Naming:

| Prefix | Role |
|--------|------|
| `GENERATE_*` | Per-session structs from NPX / behavior / synch |
| `Estimate_*` | Loop animals, call `GENERATE_*`, save |
| `Analyze_*` | Load `.mat`, statistics and extra figures |

```
Estimate_*.m  →  GENERATE_*  →  save .mat  →  Analyze_*.m  →  Figure 2.m / Reciprocity.m / Play partner.m
```

| Analysis | Estimate | Analyze / paper plot |
|----------|----------|----------------------|
| Play-bout band-power PSTH | `Estimate_psth_band_power.m` | `Figure 2.m` |
| PSTH per behavior | `Estimate_psth_all_behaviors.m` | `Analyze_psth_all_behaviors.m` |
| PSTH per behavior, delta / theta / gamma (same alignments; LFP loaded once per animal) | `Theta frequency coupling/Estimate_psth_all_behaviors_theta_gamma.m` | `Analyze_psth_all_behaviors_theta_gamma.m` (grand averages and condition differences); `Theta frequency coupling/Analyze_psth_preonset_spectrum.m` (pre-onset spectrum and the per-animal check) |
| Classify two Type2 groups from time-wrapped band power, pooled across sessions and animals | (uses the per-behavior PSTH) | `Analyze_behavior_class_from_timewrap_power.m` |
| Area maps | `Estimate_psth_area_maps.m` | `Analyze_psth_area_maps.m` |
| Call-locked PSTH | `Estimate_psth_calls_all_animals.m` | `Figure 2.m` `%% 13`–`%% 17` |
| GLM / unique $R^2$ | `Estimate_psth_all_regressors.m` | `Figure 2.m` `%% 7` |
| Reciprocity | (uses regressor PSTH) | `Reciprocity.m` |
| Partner identity | (uses play-bout PSTH) | `Play partner.m` |
| Speed vs band power | `Estimate_speed_freq_relation.m` | `Analyze_speed_freq_relation.m`; `Figure 2.m` `%% 18`–`%% 21` |
| Cross-frequency coupling | `Theta frequency coupling/Estimate_freq_coupling.m` | `Theta frequency coupling/Analyze_freq_coupling.m`; `Theta frequency coupling/CrossFreq coupling.m` |
| Frequency-resolved slow-phase/theta-power coupling, harmonic control, and direct play vs non-play interaction | `Theta frequency coupling/Estimate_frequency_resolved_theta_pac.m` (resumable overnight estimate, hierarchical inference, CSVs, and figures) | same script |
| Theta-envelope oscillation from 0.1–6 Hz and behavior-onset locking | `Theta envelope/Estimate_theta_envelope_delta.m` | `Theta envelope/Analyze_theta_envelope_delta.m` |

The original (pre-v2) Figure 2 pipeline lives outside this repository, in the parent folder `PlayBout Analysis/Figure 2 Supporting codes/`.

---

## Figure 3

<img src="Paper figures/Figure 3.png" alt="Figure 3" width="520">

**Panel table for the figure above (Figure 3).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Example LFP and delta trough/peak convention | `Figure 3/Figure 3a-e.m` | `%% 2 FIg 3a`; example traces in `%% 16 (Fig 3a-b)` |
| b | Example neuron phase histogram and delta-aligned PSTH | `Figure 3/Figure 3a-e.m` | `%% 16 (Fig 3a-b)` |
| c | Population preferred-phase histogram | `Figure 3/Figure 3a-e.m` | `%% 7 (Fig 3c)` |
| d | Locked / unlocked / unclassified fractions by area | `Figure 3/Figure 3a-e.m` | `%% 13 (Fig 3d)` |
| e | Phase locking during play vs non-play | `Figure 3/Figure 3a-e.m` | `%% 14`–`%% 15 (Fig 3e)` |
| f | Modulated locked and unlocked neurons by area | `Figure 3/Supporting codes/Estiamte_activation_index_and_other_variables.m` | inhibition / excitation block |
| g | LPAG activation index by locking type and behavior | `Figure 3/Figure 3g-h Activation Index.m` | `%% 4 Fig 3g` |
| h | Activation-index time course, LPAG and VLPAG | `Figure 3/Figure 3g-h Activation Index.m` | `%% 3: Fig 3h` (same section also plots SC, DLPAG, and DR) |
| i | Example coincident-spike cross-correlogram | `Figure 3/Figure 3i cross correlogram.m` | `%% 7 Fig 3i` (`GENERATE_CROSS_CORR_EXAMPLE`) |
| j | Delta phase of coincident spikes | `Figure 3/Fig 3j.m` | `%% Fig 3j` |
| k | Between-area coincidence change around play | `Figure 3/Figure 3k Coincident events.m` | `%% Fig 3k` |

`Figure 3/Supporting codes/` holds GENERATE / Estimate / ANALYZE pipelines that build the `.mat` files those plots load. `Estiamte_activation_index_and_other_variables.m` section 8 writes the example-plot checkpoint used by `SuppFig4 ActivationIndex Example.m`.

### Figure 3e delta-power control

Both pipelines use `\\experimentfs.home.bccn-berlin.de\experiment\PlayNeuralData\...`.
The earlier one is unchanged and keeps writing
`Data/Analysis results/phase locking power control/`:

```
Estimate_phase_locking_power_control.m
  → GENERATE_PHASE_LOCKING_POWER_CONTROL.m
  → Analyze_play_ppc_amplitude_matched.m
```

It matches one-second play and pre-play epochs by log-delta power. Its null
uses pre-play epochs only. Existing session files are skipped.

The power-contrast pipeline is separate and writes
`Data/Analysis results/phase locking power contrast/`:

```
Estimate_phase_locking_power_contrast.m
  → GENERATE_PHASE_LOCKING_POWER_CONTRAST.m
  → Analyze_play_ppc_power_contrast.m
```

Its null uses every non-play second inside each Partners session: before the
first play bout, between bouts, and after the last bout. Three tail widths
stay within twice the group size, spaced so the power gap changes in equal
steps, and each width that can supply distinct groups receives the same
number of draws. The rows entered in the model are saved as
`neuron_model_table`. Trough-locked cells come from the existing Figure 3
labels (`EntireSession.PPCPval < 0.01` and preferred angle outside ±π/2).
The overall result averages residual PPC change within animal.

---

## Figure 4

<img src="Paper figures/Figure 4.png" alt="Figure 4" width="800">

**Panel table for the figure above (Figure 4).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Neurons modulated by at least one play behavior, clustered by self-driven play specificity | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | warped play specificity |
| b | Play specificity of those clusters | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | `%% FIGURE 4 - LEAVE-ONE-ANIMAL-OUT` (panel B) |
| c | Trough-locked, peak-locked, and unlocked neurons by cluster in LPAG and VLPAG | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | `%% Figure Specificity panel C` |

`Figure 4/Figure_4_Panels_abc_Extended_Fig_6_ab_v2.m` is the earlier copy of these main panels. Both scripts load `delta_all_neurons_v2.mat` and call `load_modulated_play`.

---

## Figure 5

<img src="Paper figures/Figure 5.png" alt="Figure 5" width="800">

**Panel table for the figure above (Figure 5).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Neck pounce: drawing, probability around a play bout, and motion–USV space | — (illustration) | — |
| b | Trough-locked neurons modulated by neck pounce, warped along the probe | `Figure 5/Figure_5_Panels_bd_v1.m` | whole script |
| c | Same as (a) for neck pounce with immobilization | — (illustration) | — |
| d | Same as (b) for neck pounce with immobilization | `Figure 5/Figure_5_Panels_bd_v1.m` | whole script |
| e | LPAG versus VLPAG decoder separating the two pounces | `Figure 5/Figure_5_Panel_e_v2.m` | whole script |
| f | Overlap of trough-locked responses to the two pounces, after split-half reliability | `Figure 5/Figure_5_Panel_f.m` | run `Estimate_Fig_5_f_data_and_split_halve_reliability_ceiling.m` first |
| g | Excited and inhibited trough-locked neurons correlated with pounce length | — | — |
| h | USV rate around pounce and pounce with immobilization | — | — |
| i | Partner play probability around the two pounces | `Figure 1/Behavior probability by actor/Analyze_actor_behavior_probability.m` | after `Estimate_actor_behavior_probability.m` |

`Figure 5/Figure_5_Panel_e_v1.m` is the earlier early, late, and sustained pounce-response script.

---

## Figure 6

<img src="Paper figures/Figure 6.png" alt="Figure 6" width="520">

**Panel table for the figure above (Figure 6).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Dual-animal delta traces during play | — (illustration); traces from MI structs | — |
| b | Bout-aligned delta heatmaps and mutual information | `Figure 6/Figure 6 Basic MI.m` | `%% FIg 6b` |
| c | Same as (b), shuffled row order | `Figure 6/Figure 6 Basic MI.m` | `%% FIg 6b` |
| d | Mutual information vs shuffled bouts | `Figure 6/Figure 6 Basic MI.m` | `%% Fig 6d` |
| e | Inter-animal delta correlation during pre-play and play | `Figure 6/Supplementary codes/Figure_6_e_Extended_Fig_10_a.m` | whole script |
| f | Delta-LFP cross-correlogram vs lag | `Figure 6/Fig 6f.m` | `%% Fig 6f: plot` |
| g | Time-resolved MI around play onset | `Figure 6/Figure 6 Basic MI.m` | `%% Fig 6g,h` |
| h | Same as (g) for non-play | `Figure 6/Figure 6 Basic MI.m` | `%% Fig 6g,h` |
| i | Mutual information by frequency band | `Figure 6/Fig 6i.m` | `%% Fig 6I` |

Rebuild MI / CCG structs from two-animal recordings with `Figure 6/Supplementary codes/Estiamte animal aynch all animals.m` and `Estiamte animal aynch all animals_cross_correlograms.m`. The two-animal control scripts are listed under Extended Data Fig. 10.

---

## Extended Data Fig. 1

<img src="Paper figures/Extended Data Fig 1.png" alt="Extended Data Fig. 1" width="800">

**Panel table for the figure above (Extended Data Fig. 1).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | LDA schematic on the motion–USV features | — (illustration); features from `Figure 1/LDA analysis/Obtain_Feature_USV_space.m` | — |
| b | Behavior-classification confusion matrix | `Figure 1/Figure 1 LDA.m` | `%% Fig S1B` |
| c | Multidimensional scaling of behavioral centroids | `Figure 1/Figure 1 LDA.m` | `%% Fig S1C` |
| d | Play–bite score by behavior | `Figure 1/Figure 1 LDA.m` | `%% Fig S1D` |
| e | HMM schematic | — (illustration) | — |
| f | Behaviors time-warped to high-activity onset and offset | `Figure 1/Figure 1 HMM.m` | `%% Fig S2D` |
| g | High-activity raster with play overlay | `Figure 1/Figure 1 HMM.m` | `%% Fig S2E` |
| h | Call rate, engaged versus unengaged | `Figure 1/Figure 1 HMM.m` | `%% Fig S2F` |
| i | Engaged versus unengaged classification | `Figure 1/HMM modeling/Load_HMM_outputs_and_analyze.m` | `%% 5` |
| j | Play probability around engaged and unengaged states | `Figure 1/Figure 1 HMM.m` | `%% Fig S2H` |
| k | Second engagement peak versus shuffled sequences | `Figure 1/Figure 1 HMM.m` | `%% Fig S2I` |

---

## Extended Data Fig. 2

<img src="Paper figures/Extended Data Fig 2.png" alt="Extended Data Fig. 2" width="800">

**Panel table for the figure above (Extended Data Fig. 2).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Behavior probability around time-warped play-bout onset and offset | `Figure 1/Behavior probability/Analyze_behavior_probability.m` | after `Estimate_behavior_probability.m` |
| b | First behavior in each play bout, and non-play in the first second | `Complementary figures/Extended_Fig_2_b_c_d_e_Bout_Composition.m` | `%% FIGURE 1: PLAY-BOUT COMPOSITION` |
| c | Latency to the partner's first behavior | `Complementary figures/Extended_Fig_2_b_c_d_e_Bout_Composition.m` | `%% FIGURE 3: LATENCY TO FIRST PARTNER BEHAVIOR` |
| d | Shared behavior by both partners in the first second | `Complementary figures/Extended_Fig_2_b_c_d_e_Bout_Composition.m` | `%% FIGURE 1: PLAY-BOUT COMPOSITION` |
| e | Same behavior repeated by the partner within 2.5 s | `Complementary figures/Extended_Fig_2_b_c_d_e_Bout_Composition.m` | `%% FIGURE 2: SAME-BEHAVIOR FOLLOW-UP` |
| f | Temporal overlap of play behaviors, implanted animal and partner | `Complementary figures/Extended_Fig_2_f_Temporal_overlap.m` | whole script |

---

## Extended Data Fig. 3

<img src="Paper figures/Extended Data Fig 3.png" alt="Extended Data Fig. 3" width="800">

**Panel table for the figure above (Extended Data Fig. 3).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Play-session spectrum with aperiodic, delta, and theta fits | `Figure 2/Supporting codes/LFP spectra/Analyse_play_session_lpag_spectra.m` | whole script |
| b | Centers of the detected periodic components | `Figure 2/Supporting codes/Region gaussian centers/Analyse_play_session_region_gaussian_centers.m` | whole script |
| c | Gaussian mixture of those center frequencies | `Figure 2/Supporting codes/Region gaussian centers/Analyse_play_session_region_gaussian_centers.m` | whole script |
| d | Mean periodic spectrum after removing theta and the aperiodic fit | `Figure 2/Supporting codes/LFP spectra/Analyse_play_session_lpag_spectra.m` | whole script |
| e | Oscillatory autocorrelogram at high delta power | `Complementary figures/Analyze_play_power_acg.m` | after `Estimate_play_power_acg.m` |
| f | Non-oscillatory autocorrelogram | `Complementary figures/ACG power and locking type/Plot_acg_population_logit.m` | whole script |
| g | Oscillatory versus non-oscillatory classification of autocorrelogram features | `Complementary figures/ACG power and locking type/Plot_acg_population_logit.m` | whole script |
| h | Surrogate-normalized autocorrelograms of the two classes | `Complementary figures/ACG power and locking type/Plot_acg_population_logit.m` | whole script |
| i | Same neuron at low and high delta power | `Complementary figures/Analyze_play_power_acg.m` | after `Estimate_play_power_acg.m` |
| j | Mean autocorrelograms, low versus high delta power | `Complementary figures/Analyze_play_power_acg.m` | after `Estimate_play_power_acg.m` |
| k | Oscillatory strength and trough prominence, low versus high delta power | `Complementary figures/Analyze_play_power_acg.m` | after `Estimate_play_power_acg.m` |

---

## Extended Data Fig. 4

<img src="Paper figures/Extended Data Fig 4.png" alt="Extended Data Fig. 4" width="800">

**Panel table for the figure above (Extended Data Fig. 4).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Delta power around pounce and pounce with immobilization | `Figure 2/Supporting codes/Theta frequency coupling/Analyze_psth_all_behaviors_theta_gamma.m` | after `Estimate_psth_all_behaviors_theta_gamma.m` |
| b | Speed around the engaged state, and play versus non-play at matched speed | `Figure 2/Supporting codes/Speed and peak frequency/Analyze_speed_freq_relation.m` | after `Estimate_speed_freq_relation.m` |
| c | Distance around the engaged state, and play versus non-play at matched distance | `Figure 2/Supporting codes/Speed and peak frequency/Analyze_distance_freq_relation.m` | whole script |
| d | Added explained variance from the self versus other contrast | `Figure 2/Figure 2.m` | `%% 7 (Figre 2g, Supp Fig 4c,f)` |
| e | Share of play time that is reciprocal | `Figure 2/Reciprocity.m` | `%% 8 (Supp Fig 3a)` |
| f | Delta power, reciprocal versus non-reciprocal, per animal | `Figure 2/Reciprocity.m` | `%% 11 (Fig 2h, Supp Fig 3b,c)` |
| g | Same comparison while the recorded animal is playing | `Figure 2/Reciprocity.m` | `%% 11 (Fig 2h, Supp Fig 3b,c)` |
| h | Reciprocity-index schematic and histogram | `Figure 2/Reciprocity.m` | `%% 8` / `%% 11` |
| i | Reciprocity index versus delta power | `Figure 2/Reciprocity.m` | `%% 12 (Supp Fig 3e,f)` |
| j | Per-animal Spearman correlation | `Figure 2/Reciprocity.m` | `%% 12 (Supp Fig 3e,f)` |
| k | Play time with the first versus second partner | `Figure 2/Play partner.m` | `%% 6 (Supp Fig 2h)` |
| l | Delta-power difference, first versus second partner | `Figure 2/Play partner.m` | `%% 6 (Supp Fig 2h)` |
| m | Pre-play delta-power difference | `Figure 2/Play partner.m` | `%% 4 Supp Fig 2i` |

---

## Extended Data Fig. 5

<img src="Paper figures/Extended Data Fig 5.png" alt="Extended Data Fig. 5" width="800">

**Panel table for the figure above (Extended Data Fig. 5).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Theta power at play-bout onset | `Figure 2/Figure 2.m` | `%% 12 (Fig 2e,f and Supp Fig 4a,d)` (theta) |
| b | Theta power versus speed | `Figure 2/Figure 2.m` | `%% 21 (Fig Supp 4b)` |
| c | Unique $R^2$ for theta-power regressors | `Figure 2/Figure 2.m` | `%% 7 (Figre 2g, Supp Fig 4c,f)` (theta) |
| d | Added explained variance from the self versus other contrast, theta | `Figure 2/Figure 2.m` | `%% 7` (theta) |
| e | Gamma power at play-bout onset | `Figure 2/Figure 2.m` | `%% 12` (gamma) |
| f | Gamma and delta power aligned to USVs | `Figure 2/Figure 2.m` | `%% 17 (Supp Fig 4e)` |
| g | Unique $R^2$ for gamma-power regressors | `Figure 2/Figure 2.m` | `%% 7` (gamma) |
| h | Added explained variance from the self versus other contrast, gamma | `Figure 2/Figure 2.m` | `%% 7` (gamma) |

---

## Extended Data Fig. 6

<img src="Paper figures/Extended Data Fig 6.png" alt="Extended Data Fig. 6" width="800">

**Panel table for the figure above (Extended Data Fig. 6).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | LPAG play-bout heatmap by locking type | `Figure 3/SuppFig4 ActivationIndex Example.m` | example heatmap |
| b | Median population rate, peak, trough, and unlocked | `Figure 3/SuppFig4 ActivationIndex Example.m` | same section |
| c | Same populations as activation index | `Figure 3/SuppFig4 ActivationIndex Example.m` | same section |
| d | Activation index in SC, DLPAG, and DR, self and other | `Figure 3/Figure 3g-h Activation Index.m` | `%% 3: Fig 3h (and Supp Fig 5d)` |
| e | Leave-one-animal-out activation index in SC, LPAG, and VLPAG | `Figure 3/Supporting codes/Analyze_activation_index_by_animal.m` | whole script |
| f | Trough versus peak population activity by behavior, with leave-one-animal-out | `Figure 3/Fig A1-A7 behavior modulation.m` | `%% A1` |

---

## Extended Data Fig. 7

<img src="Paper figures/Extended Data Fig 7.png" alt="Extended Data Fig. 7" width="800">

**Panel table for the figure above (Extended Data Fig. 7).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Dual-area histology | — (illustration) | — |
| b | Example coincident spikes from two trough-locked neurons | `Figure 3/Figure 3i cross correlogram.m` | `%% 7 Fig 3i, and Supp Fig 5g` |
| c | Coincidence raster and mean count versus play onset | `Figure 3/Figure 3i cross correlogram.m` | `%% 7 Fig 3i, and Supp Fig 5g` |
| d | Synchronization change around play, by area pair | `Figure 3/Supporting codes/ANALYSE suprise statistics  all aniamls.m` | `%% X Plot (with empty bar plotS, as on Supp Figure)` |
| e | Waveforms of synchronous versus other spikes | `Synchronous spike artifacts/Analyze_sync_spike_waveforms.m` | after `Estimate_sync_spike_waveforms.m` |
| f | Peak-to-peak profile and autocorrelogram of synchronous spikes | `Synchronous spike artifacts/Plot_sync_spike_acg_and_waveforms.m` | whole script |
| g | Normalized spatial range, including pairs at least 500 µm apart | `Synchronous spike artifacts/Plot_sync_spike_acg_and_waveforms.m` | whole script |

---

## Extended Data Fig. 8

<img src="Paper figures/Extended Data Fig 8.png" alt="Extended Data Fig. 8" width="800">

**Panel table for the figure above (Extended Data Fig. 8).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Delta power for each play and non-play behavior, self and other | `Complementary figures/Extended_Fig_8_a_delta_per_behavior.m` | `%% FIT ORIGINAL LME FOR EACH BEHAVIOR AND ROLE` |
| b | Activation index by PAG column and locking type, for each behavior | `Figure 3/Figure 3g-h Activation Index.m` | `%% 4 Fig 3g` |

---

## Extended Data Fig. 9

<img src="Paper figures/Extended Data Fig 9.png" alt="Extended Data Fig. 9" width="800">

**Panel table for the figure above (Extended Data Fig. 9).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Stability of cluster assignment, and leave-one-animal-out specificity | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | stability plot and `%% FIGURE 4 - LEAVE-ONE-ANIMAL-OUT` |
| b | Leave-one-animal-out difference in cluster rank, trough or unlocked versus peak | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | `%% FIGURE 4 - LEAVE-ONE-ANIMAL-OUT` |
| c | Play-specificity difference, self versus other, by locking type | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | `%% Peak vs Trough specificity` |
| d | Recruited LPAG neurons for each self- versus other-driven behavior | `Figure 4/Figure_4_Panels_abc_ExDatFig_9_abcd.m` | self versus other behavior section |
| e | Decoder of self versus other pounce, stacked by locking type | `Figure 4/Extended_Fig_6_c_v2.m` | whole script |

---

## Extended Data Fig. 10

<img src="Paper figures/Extended Data Fig 10.png" alt="Extended Data Fig. 10" width="800">

**Panel table for the figure above (Extended Data Fig. 10).**

| Panel | What it is | Script | Section |
|-------|------------|--------|---------|
| a | Inter-animal delta correlation, session-wide and in the first second after onset | `Figure 6/Supplementary codes/Figure_6_e_Extended_Fig_10_a.m` | whole script |
| b | Raw and behavior-regressed correlation from −1 to +2 s | `Figure 6/Supplementary codes/Extended_Fig_10_b_d.m` | set `overal_correlation_time = [-1 2]` (`for PANEL B`) |
| c | Gain in prediction when the partner's delta power is added | `Figure 6/Supplementary codes/Extended_Fig_10_c_alla_Kingsbury.m` | Model 2 minus Model 1 |
| d | Session-wide correlation as a function of lag | `Figure 6/Supplementary codes/Extended_Fig_10_b_d.m` | `overal_correlation_time = [-5 10]` (`for PANEL D`) |
| e | Nulls matched on USVs, bout duration, speed, and distance | `Figure 6/Supplementary codes/Extended_Fig_e_USV_control_v1.m`; `Extended_Fig_e_DURATION_control_v1.m`; `Extended_Fig_e_Distance_Speed_control_v1.m` | whole scripts |
| f | Correlation for each play and non-play behavior | `Figure 6/Supplementary codes/Extended_Fig_10_g_asymmetric_v2.m` | per-behavior `r_sel` |
| g | Play versus non-play and asymmetric versus remaining behaviors | `Figure 6/Supplementary codes/Extended_Fig_10_g_asymmetric_v2.m` | `%% BARPLOT` and `%% TWO-FACTOR LINEAR MIXED-EFFECTS MODEL` |
| h | Close versus far non-play, and concurrent events at large distance | `Figure 6/Supplementary codes/Extended_Fig_10_h_close_far.m`; then `Extended_Fig_10_h_rightmost_v4.m` | same MATLAB session; the second script uses variables from the first |

---

## Complementary figures

Same GENERATE → Estimate → Analyze layout as Figure 2/3, for analyses that are not numbered paper panels. Full run table: [`ANALYSES.md`](ANALYSES.md). Play-bout composition, temporal overlap, and delta power by behavior are Extended Data Figs. 2 and 8 above.

### LIF neuron model

`Complementary figures/LIF neuron model.ipynb` — leaky integrate-and-fire network (Python / NumPy / SciPy).

| Step | What it does |
|------|----------------|
| Define | `simulate_n_lif_same_input_v2`: membrane $\tau_m$, threshold/reset, refractory period, synaptic current; Poisson background plus a sine-modulated oscillatory Poisson (shared across cells or independent) |
| Estimate | Grid over oscillatory amplitude $A$ and background rate $R_{\mathrm{bg}}$ |
| Save | `sim_shared_grid.pkl` / `sim_NOT_shared_grid.pkl` (local checkpoints, not in git; ~1 GB each) |
| Analyze | CCG, coincidence-event phases, cycle PSTH, MVL and PPC vs $A$ and $R$ |

Toggle `is_shared=True/False` (and the matching pickle) to compare common vs private oscillatory drive. `compute_ppc` matches `Custom functions/ppc.m`.

### Spike-train parsing

Per-neuron firing runs on PAG LFP, band set by `Hd_freq` (default delta `[1 6]` Hz).

```
Estimate_spike_train_parsing.m  →  GENERATE_SPIKE_TRAIN_PARSING  →  per-session .mat  →  Analyze_spike_train_parsing.m
```

`GENERATE_SPIKE_TRAIN_PARSING` stores run tables with cycle PSTHs, sine fits, MVL/PPC vs circularly shifted trains, and count autocorrelograms. Analyze loads the pooled file plus later per-animal `.mat`s one session at a time (files are several GB). It keeps delta-locked cells from `delta_all_neurons_v2.mat`, splits runs into low vs high PPC, overlap-pools autocorrelograms (`sum counts / sum (T-|lag|)`), and compares them to session-unlocked cells (also split by run PPC). Paired signrank on lag-window mass.

### Acute phase locking

Green-window LFP and breathing phase locking on acute NPX sessions (`Data/Acute data/YYYYMMDD_N`).

```
Estimate_acute_phase_locking.m  →  GENERATE_ACUTE_PHASE_LOCKING  →  acute_phase_locking_<band>.mat  →  Analyze_acute_phase_locking.m
```

`Analyze_acute_phase_locking.m` plots preferred-phase histograms and Fig 3-style peak/trough PSTH heatmaps, tests whether delta trough-locked cells are more often breathing-locked (Fisher; chi-square alongside), and repeats the LFP × breathing 2×2 and the proportion test for Superior Colliculus, PAG, and Raphe (`NeuronSummary.xlsx`).

### Acute stim / call responses

Call onset/offset and green-window spike PSTHs on the same acute sessions.

```
Estimate_stim_call_responses.m  →  GENERATE_STIM_CALL_RESPONSES  →  stim_call_responses_<band>.mat
```

Calls whose onset falls within `stim_blank` (default 100 ms) after StimEnd are dropped. Session-wide 10 ms rate is z-scored after NaN-ing samples within `stim_blank` of StimEnd. Output identity fields match `GENERATE_ACUTE_PHASE_LOCKING` so the two can be joined later.

---

## Setup after cloning

1. Clone this repository.
2. Download the data bundle(s) (see [Data availability](#data-availability)).
3. Extract so `Data/` sits next to `Figure 1/`–`Figure 6/`.
4. Scripts use UNC paths under  
   `...\play bout analysis behavior and physiology\Data\`.
5. Run `add_repo_paths.m` before estimate / example-CCG scripts. It adds `Figure 2/Supporting codes` with its theme folders, and `Figure 3/Supporting codes`.
6. Add shared helpers (`play_bout`, `readNPY`, `run_umap`, `wrap_probe_values`, circular statistics).

---

## Data availability

**Data are not stored in this GitHub repository** (too large for git; see `.gitignore`).

### Figure 1

- `Behavior backups/` — manual annotations (`.txt`)
- `Traking backups/` — output of `manual traking/manual_traking.m` (`traking_structure` `.mat` files). On disk this is `Data/Traking backups/`.
- `Analysis results/locomotive behaviors 2 partners/`
- `Analysis results/Behavior classification/` — trained LDA models
- `Analysis results/HMM 2 and 3 states 2 partners/`
- `HMM data/HMM raw data/` — state sequences, transition matrices, and `PropAndTime.mat`
- `Synch data/` — including `B1D1 1013 Dual\synch_model_video2audio.mat` for Fig 1b
- `CallDetectionBackup/` — example `.wav` + `_Stats.xlsx` (Fig 1b)

### Figure 2

`Data/Analysis results/psth power by frequency and behavior/`

File combinations: `Figure 2/Figure 2 Psth animal names and result combinations.txt`.

Example traces also need `Data/Synch data/<animal>/` and `Data/NPX data/NPX raw data/<animal>/` (`LFP_PAG.dat` or `.mat`, `chann_map_PAG.mat`).

### Figure 3

- `Data/Analysis results/phase locking data/`
- `Data/Analysis results/Cross_correlogram/`
- `Data/Analysis results/activation index/` — `activation_index_section6.mat` for Fig 3g–h; `activation_index_example_plot.mat` for `SuppFig4 ActivationIndex Example.m`. Rebuild both with `Figure 3/Supporting codes/Estiamte_activation_index_and_other_variables.m` (sections 6 and 8).

### Figures 4–5 and Extended Data Figs. 6 and 9

- Scripts load `delta_all_neurons_v2.mat` from a Theta psth analysis-results folder (paths in the `.m` files point at the lab share; locally this is typically under `Data/Analysis results/`).
- They also call `load_modulated_play` (not yet vendored in this repository).

### Figure 6

- `Data/Analysis results/Theta psth/` — MI and two-animal CCG structs
- `Data/TWO ANIMALS/` — raw dual-animal sessions (to rebuild structs)

### Complementary figures

- `Data/Analysis results/spike train parsing/` — pooled and per-animal parsing structs
- `Data/Analysis results/phase locking data/delta_all_neurons_v2.mat` — delta-lock labels used by `Analyze_spike_train_parsing.m`
- `Data/Acute data/` — acute sessions (`YYYYMMDD_N`) plus `population analysis/`
- `Data/Analysis results/acute phase locking/` — pooled `acute_phase_locking_*.mat`, `stim_call_responses_*.mat`, and interval figures
- `Complementary figures/sim_shared_grid.pkl` and `sim_NOT_shared_grid.pkl` — LIF grid checkpoints (local only; not in git)

### Where to download data

> **Update these links before leaving the lab:**

| Archive | Link | Notes |
|---------|------|--------|
| Zenodo (recommended) | `[DOI or URL]` | Permanent DOI; good for publications |
| OSF | `[URL]` | Alternative open archive |
| Lab / institutional storage | `[URL]` | If Zenodo/OSF not used |

---

## Citation

If you use this code, cite the associated publication and the data DOI once registered.

## Contact

> **Update before archiving:** `[your email]`
