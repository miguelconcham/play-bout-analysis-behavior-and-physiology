# Cross-channel delta mutual information

This analysis is separate from the original Figure 6 MI code.

## 1. Estimate and save each session

Open `RUN_estimate_cross_channel_delta_mi.m`, edit its `SETTINGS` section,
and press **Run** in MATLAB. No function inputs are required.

The equivalent command-line use is:

```matlab
run('<repository>/add_repo_paths.m')
generation_log = GENERATE_cross_channel_delta_mi();
```

The generator saves one `cross_channel_delta_mi_*.mat` file per two-animal
session. For each session it estimates 1–4 Hz power in every LFP channel and
calculates:

- mid-LPAG channel of animal A versus every channel of animal B;
- every channel of animal A versus the mid-LPAG channel of animal B.

The mid-LPAG pair appears once. Its MI and shuffle percentile are subtracted
from every other pair to obtain the change measures.

The default 10,000 trial-order shuffles match the original Figure 6 analysis.
For a quick pipeline check, use fewer shuffles explicitly:

```matlab
options.estimator_options.n_iterations = 100;
options.session_names = "animalA animalB session-name";
generation_log = GENERATE_cross_channel_delta_mi([], [], options);
```

Channel locations are auto-discovered in each session folder when named, for
example, `chann_map_<animal>.mat` or `channel_locations_<animal>.csv`.
Alternatively, provide a resolver for maps stored elsewhere:

```matlab
options.channel_geometry_resolver = ...
    @(session_path, animal_names) my_map_lookup(session_path, animal_names);
```

The resolver returns a 1-by-2 cell. Each element can be a MAT path containing
`xcoords`, `ycoords`, and `chanMap`, or a table with `LFPRow`, `Xum`, and
`Yum`. A shared `chann_map_PAG.mat` in a session folder is applied to both
animals. Set `estimator_options.channel_map_zero_based` when map indexing
cannot be inferred from the presence of channel zero.

## 2. Pool sessions and analyze distance trends

```matlab
analysis = Analyze_cross_channel_delta_mi_distance();
```

The analyzer writes pooled CSV/MAT results, simple dorsal and ventral linear
fits, exploratory mixed-effects fits, and a four-panel scatter summary. It
does not close the figure; the summary remains open and visible in MATLAB.

Distance is the Euclidean channel-to-reference separation from the channel
map, signed by the depth difference: positive/higher depth is dorsal and
negative/lower depth is ventral. If lateral coordinates are unavailable,
absolute depth separation is used. The simple fits use absolute distance
within each direction. The pooled mixed model uses session and
stable animal/dyad effects plus a session-by-varied-animal distance slope,
because neighboring channels are repeated spatial measurements, not
independent animals.
