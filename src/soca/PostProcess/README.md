# PostProcessIce: the sea-ice analysis increment in a CICE restart

`PostProcessIce` applies the sea-ice concentration increment of the analysis to a
per-category CICE restart, so that the model can start from it. CICE does no
clean-up when it reads a restart, so what is written here has to be a state the
model could have produced itself.

Thickness and snow depth increments are read by the applications but not applied yet.

## What it guarantees

- **Increments only.** A cell whose increment is at or below `min increment` is
  written exactly as it was read. A zero increment gives an identical restart.
- **Ice that survives keeps its properties.** Only `aicen`, `vicen` and `vsnon`
  change. Thickness, snow depth and every tracer of a category that still has ice
  are untouched.
- **Every per-category variable has a rule.** The list of variables comes from the
  restart file. A per-category variable the code has no rule for stops the run
  with its name; it is never passed through stale.
- **Every changed cell is checked** before it is written (areas, sum of areas,
  thickness inside its category, enthalpy and surface temperature in range, empty
  categories in the empty state). A failure stops the run with the location.
- **Land is written as 0**, as before. Non-zero input values on land are counted
  in a warning.

## Rules

`Δa` is the concentration increment of the cell. An increment never does the
opposite of its sign.

**Δa < 0: remove the thinnest ice first.** The target is `max(0, Σaicen + Δa)`; a
target below `min concentration` becomes 0. Area is taken from category 1 upward.
A partly removed category has `aicen`, `vicen` and `vsnon` multiplied by one
factor, so what remains has the same thickness, snow depth and tracers. An
emptied category gets the empty state.

> Category 1: area 0.04, 0.3 m. Category 2: area 0.30, 1.0 m. Δa = −0.10.
> Category 1 is emptied. Category 2 gives the other 0.06 and is left with area
> 0.24, still 1.0 m thick with the same snow depth.

**Δa > 0: extend the thinnest ice, or create new ice.** The target is
`min(1, Σaicen + Δa)`. Look at the thinnest category that has ice:

- If it is category 1, or not thicker than `max thickness of added ice`, it covers
  more of the cell: `aicen`, `vicen` and `vsnon` are multiplied by one factor.
- Otherwise new ice is created in category 1 at `new ice thickness`.

> Category 2: area 0.30, 1.0 m of ice, 0.10 m of snow. Category 4: area 0.50,
> 3.0 m. Δa = +0.05. The thinnest ice is 1.0 m, below the limit of 1.39 m, so
> category 2 grows to area 0.35 at the same thickness and snow depth. Cell volume
> +0.05 m.
>
> Only category 4: area 0.50, 3.0 m. Δa = +0.05. The thinnest ice is above the
> limit, so category 1 gets new ice: area 0.05, 0.2 m. Cell volume +0.01 m.
> Extending the 3 m ice instead would add +0.15 m.

With `max thickness of added ice: 0`, added area always goes to category 1.

**Empty state.** The values the model keeps in categories without ice are read from
the restart before anything is changed (they depend on the model configuration;
the snow grain radius, for example). `Tsfcn` of an empty category holds the
freezing temperature of the cell, which is where the code takes it from.

**New ice.**

| Variable | Value |
|---|---|
| `Tsfcn` | freezing temperature of the cell, not above −1.8 °C |
| `sice00k` | Icepack's initial salinity profile (0.27 ppt at the top to 3.2 ppt at the bottom for 7 layers) |
| `qice00k` | mushy enthalpy of the layer at that temperature and salinity |
| `alvl`, `vlvl` | 1 (level ice) |
| `iage`, `apnd`, `hpnd`, `ipnd`, `smliq00k` | 0 |
| `qsno00k` | the model's value on snow-free ice; with `new ice snow ratio` above 0, snow at the same temperature |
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
  new ice thickness: 0.2                 # m, must lie in category 1
  new ice snow ratio: 0.0                # snow depth / ice thickness on new ice
  max thickness of added ice: 1.39       # m
  max snow to ice thickness ratio: 0.25  # limit for snow created here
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
