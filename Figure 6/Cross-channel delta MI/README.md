# Cross-channel delta mutual information

This analysis is separate from the original Figure 6 MI code.

## 1. Estimate and save each session

Open `Estimate_cross_channel_delta_mi.m`, edit its `SETTINGS` section if
needed, and press **Run** in MATLAB. It loops over the session folders and
calls `GENERATE_cross_channel_delta_mi` once for each session. No function
inputs or repository-wide path setup are required.

Before estimating a session, the script reads the session's single
`settings*.xml` file and creates:

- `chann_map_<first animal>.mat` from the first configured probe port;
- `chann_map_<second animal>.mat` from the second configured probe port.

With `probe_ports = []`, two-probe XML files automatically use positions
`[1 2]`, and three-probe XML files use positions `[2 3]`, matching the
supplied recordings. Use `probe_indices_by_session` only for an exception:

```matlab
probe_indices_by_session = {
    'animal1 animal2 date', [2 3]
};
```

The positions select entries in XML order; the corresponding physical port
numbers are then detected automatically. Set `probe_ports` explicitly, such
as `[3 1]`, only for a global physical-port override. Existing map files are
preserved unless `overwrite_channel_maps` is `true`.

The generator saves one `cross_channel_delta_mi_*.mat` file per two-animal
session. For each session it estimates 1–4 Hz power in every LFP channel and
calculates:

- mid-LPAG channel of animal A versus every channel of animal B;
- every channel of animal A versus the mid-LPAG channel of animal B.

The mid-LPAG pair appears once. Its MI and shuffle percentile are subtracted
from every other pair to obtain the change measures.

The default 10,000 trial-order shuffles match the original Figure 6 analysis.
For a quick pipeline check, set this directly in the Estimate script:

```matlab
n_iterations = 100;
sessions_to_estimate = {'animalA animalB session-name'};
```

Channel locations are auto-discovered in each session folder when named, for
example, `chann_map_<animal>.mat` or `channel_locations_<animal>.csv`.
Each geometry source can be a MAT file containing `xcoords`, `ycoords`, and
`chanMap`, or a table with `LFPRow`, `Xum`, and `Yum`. A shared
`chann_map_PAG.mat` in a session folder is applied to both animals.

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
