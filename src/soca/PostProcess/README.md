# PostProcessIce: the sea-ice analysis increment in a CICE restart

`PostProcessIce` applies the sea-ice increments of the analysis to a per-category
CICE restart, so that the model can start from it: the concentration increment
always, the thickness and snow depth increments when they are switched on. CICE
does no clean-up when it reads a restart, so what is written here has to be a
state the model could have produced itself.

## What it guarantees

- **Increments only.** A cell whose increments are at or below `min increment`
  is written exactly as it was read. A zero increment gives an identical restart.
- **Ice that survives keeps its properties.** Only `aicen`, `vicen` and `vsnon`
  change. A concentration increment leaves the thickness, snow depth and every
  tracer of a category that still has ice untouched; a thickness increment changes
  only `vicen`, a snow depth increment only `vsnon`.
- **Every per-category variable has a rule.** The list of variables comes from the
  restart file. A per-category variable the code has no rule for stops the run
  with its name; it is never passed through stale.
- **Every changed cell is checked** before it is written (areas, sum of areas,
  thickness inside its category, enthalpy and surface temperature in range, empty
  categories in the empty state). A failure stops the run with the location.
- **Land is written as 0**, as before. Non-zero input values on land are counted
  in a warning.

## Rules

`Δa` is the concentration increment of the cell, `Δh` the increment of the mean
ice thickness over the ice and `Δhs` the increment of the mean snow depth over the ice
(`sea_ice_area_fraction`, `sea_ice_thickness`, `sea_ice_snow_thickness`). `Δh`
and `Δhs` are applied only with `apply thickness increment: true` and
`apply snow depth increment: true`; without them the increment needs only the
concentration. An increment never does the opposite of its sign. Thickness and
snow depth are applied first, to the ice of the background; the concentration
increment then acts on the result.

### Concentration increment Δa

The concentration of the cell goes to the target `Σaicen + Δa`, kept between 0
and 1. What is done depends on the cell:

- **The target is below `min concentration`:** the cell becomes open water. Every
  category gets the empty state.
- **The cell has no ice:** new ice is created, see "A cell without ice" below.
- **The cell has ice and keeps some:** `concentration split` chooses the categories
  that lose or gain the area. There are two splits, `thinnest first` (the default)
  and `proportional`.

Under both splits a category that loses or gains area has `aicen`, `vicen` and
`vsnon` multiplied by one factor, so its ice keeps its thickness, snow depth and
tracers. Both give the same concentration. They differ in which ice the area
comes from or goes to, and so in the ice and snow volume that changes with it:

| | `thinnest first` | `proportional` |
|---|---|---|
| Area is removed from | the thinnest category, then the next | every category, the same share of each |
| Area is added to | the thinnest category if its ice is thin; otherwise new thin ice | every category, the same share of each |
| Mean thickness and snow depth of the ice in the cell | change | do not change |
| Ice volume that changes with the area | the area times the thickness of the thinnest ice, or of the new ice | the area times the mean thickness of the cell |
| Options that act in a cell with ice | `new ice thickness`, `max thickness of added ice` | none |
| An increment followed by its opposite returns the cell | unless a category was emptied, new ice was created or a limit was reached | unless a limit was reached |

#### `concentration split: thinnest first`

Area is removed from the thinnest ice and added as thin ice, so the increment
changes little ice volume. In a cell with more than one category the mean
thickness of the ice rises when area is removed and falls when it is added.

**Δa < 0.** Area is taken from category 1 upward. A category that is used up gets
the empty state; the last one that is touched keeps the rest of its area.

> Category 1: area 0.04, 0.3 m. Category 2: area 0.30, 1.0 m. Δa = −0.10.
> Category 1 is emptied. Category 2 gives the other 0.06 and is left with area
> 0.24, still 1.0 m thick with the same snow depth. Cell volume −0.072 m.

**Δa > 0.** Look at the thinnest category that has ice:

- If it is category 1, or not thicker than `max thickness of added ice`, it covers
  more of the cell.
- Otherwise new ice is created in category 1 at `new ice thickness`, with
  `new ice snow ratio` times that thickness of snow. Δh and Δhs are not used for
  it: in a cell with ice they are changes of the ice of the background.

> Category 2: area 0.30, 1.0 m of ice, 0.10 m of snow. Category 4: area 0.50,
> 3.0 m. Δa = +0.05. The thinnest ice is 1.0 m, below the limit of 1.39 m, so
> category 2 grows to area 0.35 at the same thickness and snow depth. Cell volume
> +0.05 m.
>
> Only category 4: area 0.50, 3.0 m. Δa = +0.05. The thinnest ice is above the
> limit, so category 1 gets new ice: area 0.05, 0.2 m. Cell volume +0.01 m.
> Extending the 3 m ice instead would add +0.15 m.

With `max thickness of added ice: 0`, added area always goes to category 1.

#### `concentration split: proportional`

Every category of the cell loses or gains the same share of its area: each is
multiplied by `target / Σaicen`. The mean thickness and snow depth of the ice in
the cell do not change, so the ice and snow volume change by the same share as
the area. A category whose area would fall below the smallest that CICE keeps
(`puny`, 1e-11) gets the empty state.

> Category 1: area 0.04, 0.3 m. Category 2: area 0.30, 1.0 m. Δa = −0.10. Both
> are multiplied by 0.24 / 0.34: areas 0.028 and 0.212, thicknesses and snow
> depths as before. Cell volume −0.092 m.
>
> Category 2: area 0.30, 1.0 m. Category 4: area 0.50, 3.0 m. Δa = +0.05. Both
> are multiplied by 0.85 / 0.80: areas 0.319 and 0.531. Cell volume +0.11 m, of
> which +0.09 m in category 4.

The removed or added area has the mean thickness of the cell, the thickest
category included, so the same increment changes more ice volume than under
`thinnest first`. A small area of very thick ice that the increment multiplies
stays as thick. `new ice thickness` and `max thickness of added ice` act only in
a cell without ice.

ECMWF's ocean and sea-ice reanalysis ORAS6 shares its concentration increment
between the thickness categories in this way (Browne et al., 2026,
https://doi.org/10.5194/tc-20-3299-2026).

#### A cell without ice

Both splits create new ice here. The background thickness and snow depth are
zero, so Δh and Δhs are the thickness and snow depth of the analysis, and the new
ice takes them when they are applied: the thickness is Δh, not below
`new ice thickness` and not above `max thickness of added ice`, in the category of
that thickness; the snow depth is Δhs, not below `new ice snow ratio` and not above
`max snow to ice thickness ratio` times that thickness. Without them the new ice is
`new ice thickness` thick, in category 1.

> Open water. Δa = +0.2, Δh = 1.0 m, Δhs = 0.5 m. Category 2 gets new ice: area
> 0.2, 1.0 m thick, with 0.25 m of snow (the limit). With Δh = 3.0 m it is 1.39 m
> thick; with Δh = 0.05 m, or below zero, it is 0.2 m thick in category 1.

### Thickness increment Δh

**The mean thickness moves by Δh, inside the bounds of every category.**
The categories that have an upper bound are multiplied by one factor,
`(hb + Δh) / hb`, with `hb` their own mean thickness: they keep their proportions
and their mean moves by Δh. The thickest category has no upper bound and gets
thicker or thinner by Δh itself; under a common factor it would take most of every
increment and could grow without limit. No category changes by more than
`max thickness factor`, up or down, and none leaves the bounds of its own
category. Where a limit is reached the cell moves by less than Δh, never by more.
Only `vicen` changes: areas, snow and tracers are untouched (enthalpy and salinity
are per unit volume). Ice is not moved to the next category: that would mix its
tracers with the ice there, and the model does it properly by itself.

> Category 2 (0.64 to 1.39 m): area 0.5, 1.00 m. Category 3 (1.39 to 2.47 m): area
> 0.4, 2.00 m. Category 5 (above 4.57 m): area 0.03, 21 m. Mean thickness 2.075 m.
> Δh = +0.10 m. Categories 2 and 3 have a mean of 1.444 m, so their factor is
> 1.069: they become 1.069 m and 2.138 m thick. Category 5 becomes 21.10 m. The
> mean is 2.175 m, as asked.
>
> Without category 5 and with category 3 at 2.40 m: the factor is 1.062, category
> 3 would become 2.548 m and stops at 2.47 m. The mean moves by 0.065 m of the
> 0.10 m.

### Snow depth increment Δhs

**The snow of every category changes by one factor, up to a limit.** The
factor is `(hs + Δhs) / hs`, not below 0, with `hs` the mean snow depth over the
ice. `vsnon` of every category is multiplied by it, so the snow stays distributed
over the categories as it was. Added snow stops at
`max snow to ice thickness ratio` times the ice thickness of the category, because
the model turns snow that presses the ice surface below sea level into ice. That
happens at a ratio of 0.33 for ice without brine and at a lower one for ice with
brine, between 0.25 and 0.31 for most ice of two production restarts. Snow that is
deeper already is left alone. Snow tracers are untouched where snow remains. A category that
loses all its snow gets the model's snow-free values. If the cell has ice but no
snow at all, every category gets snow of depth `Δhs`, with the same limit, at
0 °C like the model's snowfall.

> Category 1: area 0.2, 0.30 m of ice, 0.05 m of snow. Category 3: area 0.6, 2.0 m
> of ice, 0.30 m of snow. Mean snow depth 0.2375 m; limits 0.075 m and 0.50 m.
>
> - Δhs = +0.05: factor 1.21. Snow 0.061 m and 0.363 m, mean 0.2875 m as asked.
> - Δhs = +0.20: factor 1.84. Both stop at their limit, 0.075 m and 0.50 m. Mean
>   0.394 m instead of 0.4375 m.
> - Δhs = −0.10: factor 0.58. Snow 0.029 m and 0.174 m.

### Empty state

The values the model keeps in categories without ice are read from
the restart before anything is changed (they depend on the model configuration;
the snow grain radius, for example). `Tsfcn` of an empty category holds the
freezing temperature of the cell, which is where the code takes it from.

### New ice

| Variable | Value |
|---|---|
| `Tsfcn` | freezing temperature of the cell, not above −1.8 °C |
| `sice00k` | Icepack's initial salinity profile (0.27 ppt at the top to 3.2 ppt at the bottom for 7 layers) |
| `qice00k` | mushy enthalpy of the layer at that temperature and salinity |
| `alvl`, `vlvl` | 1 (level ice) |
| `iage`, `apnd`, `hpnd`, `ipnd`, `smliq00k` | 0 |
| `qsno00k` | the model's value on snow-free ice; with snow, snow at the same temperature |
| `smice00k`, `rhos00k`, `rsnw00k` | the empty values, which are the model's new-snow values |

This is consolidated ice. It is deliberately not the frazil that Icepack's
`add_new_ice` creates under mushy thermodynamics (sea surface salinity less 3 ppt,
75% liquid), which needs about 3.5 times less heat to melt.

## Configuration

```yaml
postprocess ice:
  cice restart:
    input:  iced.2018-04-15-00000.nc     # restart of the background
    output: iced.analysis.nc
  # everything below is optional; the values shown are the defaults
  min increment: 1.0e-6                  # increments at or below this are not applied
  min concentration: 1.0e-4              # a smaller total concentration becomes open water
  concentration split: thinnest first    # or: proportional
  new ice thickness: 0.2                 # m, in category 1; the least thickness of new ice
  new ice snow ratio: 0.0                # least snow depth / ice thickness on new ice
  max thickness of added ice: 1.39       # m; new ice is not thicker, unless `new ice thickness` is
  max snow to ice thickness ratio: 0.25  # limit for snow created or added here
  apply thickness increment: false       # also apply the increment of sea_ice_thickness
  apply snow depth increment: false      # also apply the increment of sea_ice_snow_thickness
  max thickness factor: 1.4              # largest change of a category by a thickness increment
  # category bounds: [0, 0.6445072, 1.3914335, 2.4701794, 4.5672879]   # default: CICE's formula
  # budget file: ice_postproc_budget.yml     # the report below, as a file
```

The number of categories and layers and the list of variables are read from the
restart. Category bounds are computed with CICE's formula for `kcatbound = 0`;
give `category bounds` only for a model that runs another setting, with all the
digits the model uses. The run stops if an occupied category of the restart lies
outside the bounds.

Required in the restart: `aicen`, `vicen`, `vsnon`, `Tsfcn`, `qice00k`, `sice00k`,
`qsno00k`. Handled when present: `iage`, `alvl`, `vlvl`, `apnd`, `hpnd`, `ipnd`,
`smice00k`, `smliq00k`, `rhos00k`, `rsnw00k`. Each of them needs an entry in the
fields metadata file. A new tracer needs one line in `makeTracers` (`IceColumn.cc`),
one in `kFieldNames` (`PostProcessIce.cc`) and a metadata entry.

The increment must be read from file: an `increment` block without
`read_from_file: 1` gives zeros.

## Report

Written to the log, the test log and `budget file`, for each hemisphere. In
`soca_anpproc.x` the name of the budget file needs the member pattern, or all
members write the same file.

```
north:
  cells modified: 78
  categories emptied: 17
  categories created: 0
  area change, positive increments (1e3 km2): asked 0.312857, possible 0.312857, applied 0.252294
  area change, negative increments (1e3 km2): asked -0.488222, possible -0.0307979, applied -0.0365253
  change:
    area (1e3 km2): {by category: [0.221074, -0.00474591, -0.000558498, -4.44967e-08, -5.16321e-09], total: 0.215769}
    ice volume (km3): {by category: [...], total: 0.0786399}
    snow volume (km3): {by category: [...], total: 0.0165204}
    ice heat (EJ): {by category: [...], total: -0.0227564}
    snow heat (EJ): {by category: [...], total: -0.00187199}
  mean ice thickness (m): background 1.48212, change -2.03413e-05
  mean snow depth (m): background 0.233058, change -2.84818e-06
```

The area change is given separately for the cells with a positive and with a
negative increment:

- **asked**: the sum of the increments;
- **possible**: what is left of it when the concentration has to stay between 0
  and 1 (no ice to remove, or the cell is full);
- **applied**: what was changed. It differs from "possible" where a cell would end
  below `min concentration`: no ice is added there, and a removal takes all the ice.

In the example most of the negative increments fall on cells without ice, so
little of what they ask can be removed.

When the thickness or snow depth increment is applied, the report has two more
lines for each, after the area lines:

```
  ice volume change, positive thickness increments (km3): asked 1601.39, applied 1312.45
  ice volume change, negative thickness increments (km3): asked -1362.72, applied -1071.25
  snow volume change, positive snow depth increments (km3): asked 61.8944, applied 4.98139
  snow volume change, negative snow depth increments (km3): asked 0, applied 0
```

"Asked" is the increment times the ice area of the background, and "applied" the
volume the increment changed. They differ where a category reached a bound of its
category, the thickness factor or the snow limit, and where more snow was to be
removed than there is.
