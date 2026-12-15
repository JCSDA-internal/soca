#!/usr/bin/env python3
# (C) Copyright 2026- UCAR.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
"""Check per-category CICE restarts and what a post-processing step did to them.

  validate  Can CICE start from this restart? (CICE does no clean-up at read.)
  budget    What changed between a background and an analysis restart?
  selftest  Plant known faults in a synthetic restart and check they are found.

Needs numpy and netCDF4 only. Shares no code with soca, so it can judge the
soca post-processing. Exit status: 0 = passed, 1 = a check failed.
"""

import argparse
import os
import sys
import tempfile

import netCDF4
import numpy as np

# CICE / Icepack constants
RHOI, RHOS, RHOW = 917.0, 330.0, 1026.0     # kg m-3
CP_ICE, CP_OCN, LFRESH = 2106.0, 4218.0, 3.34e5
QSNO_NOSNOW = -RHOS * LFRESH                # J m-3, snow at 0 C
QMIN = -RHOI * (LFRESH + CP_ICE * 100.0)    # J m-3, fresh ice at -100 C
TSFC_MAX = 0.01                             # C; the model writes Tsfcn up to ~1e-3 above 0

EXTENSIVE = ("aicen", "vicen", "vsnon")
SNOW_TRACERS = ("qsno", "smice", "smliq", "rhos", "rsnw")   # name stems
# Ranges of the background's total concentration by which `budget` splits the ice
# volume change: ice edge, marginal ice zone, pack (1.01 so that 1 falls in the last).
CONC_CLASSES = ((0.0, 0.15), (0.15, 0.8), (0.8, 1.01))


# ------------------------------------------------------------------------------
# small helpers

def cice_bounds(ncat):
    """Category bounds as CICE computes them (kcatbound = 0, linear remapping)."""
    cc1, cc3 = 3.0 / ncat, 3.0
    cc2 = 15.0 * cc1
    h = [0.0]
    for n in range(1, ncat + 1):
        h.append(h[-1] + cc1 + cc2 * (1.0 + np.tanh(cc3 * ((n - 1) / ncat - 1.0))))
    h[-1] = np.inf     # the thickest category is open
    return np.array(h)


def liquidus_temperature(sal):
    """Melting temperature (C) of mush with bulk salinity sal (ppt), T > -7.6 C."""
    return sal / (-18.48 + 0.01848 * sal)


def category_variables(ds):
    """Names of the (ncat, nj, ni) variables, in file order."""
    return [n for n, v in ds.variables.items()
            if len(v.dimensions) == 3 and v.dimensions[0] == "ncat"]


def read(ds, name):
    return np.asarray(ds.variables[name][:], dtype=np.float64)


def is_snow_tracer(name):
    return name.startswith(SNOW_TRACERS)


class Grid:
    """Latitude, longitude, cell area (m2) and ocean mask of the CICE grid."""

    NAMES = {"lat": ("TLAT", "lat"), "lon": ("TLON", "lon"),
             "area": ("tarea", "area"), "mask": ("tmask", "mask2d")}

    def __init__(self, path, shape):
        if path is None:      # no grid: every cell is ocean with area 1 m2
            self.lat = np.ones(shape)
            self.lon = np.zeros(shape)
            self.area = np.ones(shape)
            self.ocean = np.ones(shape, dtype=bool)
            return
        with netCDF4.Dataset(path) as ds:
            got = {}
            for key, names in self.NAMES.items():
                found = [n for n in names if n in ds.variables]
                if not found:
                    sys.exit(f"{path}: none of {names} found")
                got[key] = np.asarray(ds.variables[found[0]][:], dtype=np.float64)
                got[key] = got[key].reshape(shape)
        self.lat, self.lon, self.area = got["lat"], got["lon"], got["area"]
        self.ocean = got["mask"] > 0.5


class Report:
    """Collects check results; prints them; remembers whether one failed."""

    def __init__(self, grid):
        self.grid = grid
        self.failed = 0
        self.quiet_ok = 0
        self.counts = {}

    def check(self, name, bad, values=None, hard=True, quiet=False):
        """`bad`: boolean array (ncat, nj, ni) or (nj, ni) of offending cells.
        A quiet check is printed only when it finds something."""
        count = int(bad.sum())
        self.counts[name] = count
        tag = "ok  " if count == 0 else ("FAIL" if hard else "note")
        if quiet and count == 0:
            self.quiet_ok += 1
            return 0
        print(f"  [{tag}] {name}: {count}")
        if count and hard:
            self.failed += 1
        if count and values is not None:
            idx = np.argwhere(bad)
            vals = values[bad]
            for k in np.argsort(-np.abs(vals))[:3]:
                j, i = idx[k][-2], idx[k][-1]
                cat = f" category {idx[k][0] + 1}" if bad.ndim == 3 else ""
                print(f"           value {vals[k]:.6g} at lat {self.grid.lat[j, i]:.2f}"
                      f" lon {self.grid.lon[j, i]:.2f} (j={j}, i={i}){cat}")
        return count


# ------------------------------------------------------------------------------
# validate

def validate(path, grid_path=None, bounds=None):
    """Check one restart. Returns the Report."""
    ds = netCDF4.Dataset(path)
    names = category_variables(ds)
    for required in EXTENSIVE + ("Tsfcn", "qice001", "sice001", "qsno001"):
        if required not in names:
            sys.exit(f"{path}: required variable {required} is missing")
    aice, vice, vsno = (read(ds, n) for n in EXTENSIVE)
    ncat = aice.shape[0]
    grid = Grid(grid_path, aice.shape[1:])
    bounds = cice_bounds(ncat) if bounds is None else np.append(np.array(bounds, float), np.inf)
    if len(bounds) != ncat + 1:
        sys.exit(f"need {ncat} category bounds, got {len(bounds) - 1}")
    ocean = grid.ocean[None]
    occupied = (aice > 0) & ocean
    empty = (aice == 0) & ocean
    rep = Report(grid)

    print(f"validate {path}")
    print(f"  {ncat} categories; ocean cells {int(grid.ocean.sum())},"
          f" land cells {int((~grid.ocean).sum())};"
          f" category slots occupied {int(occupied.sum())}, empty {int(empty.sum())}")
    print(f"  per-category variables ({len(names)}): {' '.join(names)}")
    print("  category bounds (m): " + " ".join(f"{b:.7f}" for b in bounds[:-1]))

    rep.check("negative aicen", (aice < 0) & ocean, aice)
    rep.check("negative vicen", (vice < 0) & ocean, vice)
    rep.check("negative vsnon", (vsno < 0) & ocean, vsno)
    total = aice.sum(0)
    rep.check("sum of aicen above 1", (total > 1 + 1e-12) & grid.ocean, total - 1)
    rep.check("ice or snow volume in an empty category",
              empty & ((vice != 0) | (vsno != 0)), vice + vsno)
    rep.check("occupied category without ice volume", occupied & (vice <= 0), aice)
    with np.errstate(invalid="ignore", divide="ignore"):
        thick = np.where(occupied, vice / np.where(aice > 0, aice, 1), np.nan)
        ratio = np.where(occupied & (vice > 0), vsno / np.where(vice > 0, vice, 1), np.nan)
    lo, hi = bounds[:-1, None, None], bounds[1:, None, None]
    tol = 1e-9
    rep.check("thickness below its category", occupied & (thick < lo - tol), lo - thick)
    rep.check("thickness above its category", occupied & (thick > hi + tol), thick - hi)

    snowfree = occupied & (vsno == 0)
    census = []
    for name in names:
        if name in EXTENSIVE:
            x = {"aicen": aice, "vicen": vice, "vsnon": vsno}[name]
        else:
            x = read(ds, name)
        nland = int((x[:, ~grid.ocean] != 0).sum())
        if nland:
            rep.check(f"{name}: non-zero on land", (x != 0) & ~ocean, x, hard=False)
        if name in EXTENSIVE:
            continue
        xe = x[empty]
        if name == "Tsfcn":
            rep.check("Tsfcn above 0 C", ocean & (x > 0), x, hard=False)
            rep.check(f"Tsfcn above {TSFC_MAX} C", ocean & (x > TSFC_MAX), x)
            rep.check("Tsfcn below -100 C", ocean & (x < -100), x)
            if xe.size:
                p = np.percentile(xe, [1, 50, 99])
                census.append(("Tsfcn", f"empty: {xe.min():.4g} .. {xe.max():.4g}"
                               f" (1/50/99%: {p[0]:.3f} {p[1]:.3f} {p[2]:.3f})"))
            continue
        vals, cnt = np.unique(xe, return_counts=True) if xe.size else (np.zeros(1), np.ones(1))
        mode = vals[np.argmax(cnt)]
        if name.startswith("qsno"):
            stale = empty & (x != 0) & (x != QSNO_NOSNOW)
        else:
            stale = empty & (x != mode)
        line = f"empty: {mode:.6g}"
        if is_snow_tracer(name) and snowfree.any():
            sf = np.unique(x[snowfree])
            line += f"; snow-free ice: {sf[0]:.6g}" + (f" .. {sf[-1]:.6g}" if len(sf) > 1 else "")
        census.append((name, line))
        rep.check(f"{name}: stale value in an empty category", stale, x, quiet=True)
        if name.startswith("qice"):
            sal = read(ds, "sice" + name[4:])
            qmelt = CP_OCN * RHOW * liquidus_temperature(np.maximum(sal, 0))
            rep.check(f"{name}: enthalpy at or above melting", occupied & (x >= qmelt), x,
                      hard=False, quiet=True)
            rep.check(f"{name}: enthalpy below -100 C ice", occupied & (x < QMIN), x, quiet=True)
        elif name.startswith("sice"):
            rep.check(f"{name}: negative salinity", occupied & (x < 0), x, quiet=True)
        elif name.startswith("qsno"):
            snow = occupied & (vsno > 0)
            rep.check(f"{name}: snow enthalpy above 0 C", snow & (x > QSNO_NOSNOW * (1 - 1e-12)),
                      x, hard=False, quiet=True)
            rep.check(f"{name}: snow enthalpy below -100 C",
                      snow & (x < -RHOS * (LFRESH + CP_ICE * 100)), x,
                      quiet=True)
        elif name in ("alvl", "vlvl", "apnd"):
            rep.check(f"{name}: outside 0..1", occupied & ((x < 0) | (x > 1 + 1e-12)), x,
                      quiet=True)
        elif name in ("hpnd", "ipnd", "iage"):
            rep.check(f"{name}: negative", occupied & (x < 0), x, quiet=True)

    print(f"  per-variable checks without a finding: {rep.quiet_ok}")
    print("  values in empty ocean categories (and on snow-free ice):")
    for text in dict.fromkeys(t for _, t in census):       # layers that agree share a line
        print(f"    {' '.join(n for n, t in census if t == text)}: {text}")
    print("  thickness (m) and snow depth / ice thickness per category:")
    for k in range(ncat):
        if occupied[k].any():
            t, r = thick[k][occupied[k]], ratio[k][occupied[k] & (vice[k] > 0)]
            print(f"    category {k + 1}: {t.min():.4f} .. {t.max():.4f};"
                  f" snow ratio above 0.25: {int((r > 0.25).sum())},"
                  f" above 0.33: {int((r > 0.33).sum())}, max {r.max():.3f}")
    pos = aice[occupied]
    if pos.size:
        print(f"  smallest occupied aicen {pos.min():.3g}")
    print(f"  result: {'PASSED' if rep.failed == 0 else f'{rep.failed} check(s) FAILED'}")
    ds.close()
    return rep


# ------------------------------------------------------------------------------
# budget

def read_increment(path, shape, names):
    """Concentration, thickness and snow-depth increments; zero when absent."""
    out = []
    with netCDF4.Dataset(path) as ds:
        for name in names:
            if name in ds.variables:
                out.append(np.asarray(ds.variables[name][:], dtype=np.float64).reshape(shape))
            else:
                out.append(np.zeros(shape))
    return out


def layer_energy(ds, stem, volume):
    """Energy per cell area (J m-2) per category: mean layer enthalpy x volume."""
    layers = sorted(n for n in ds.variables if n.startswith(stem) and n[len(stem):].isdigit())
    total = np.zeros_like(volume)
    for name in layers:
        total += read(ds, name) * volume
    return total / max(len(layers), 1)


def budget(bkg_path, ana_path, grid_path=None, incr_path=None, min_incr=1e-6,
           incr_names=("aice_h", "hi_div_aice_h", "hs_div_aice_h")):
    """Compare an analysis restart with its background. Returns the Report."""
    b, a = netCDF4.Dataset(bkg_path), netCDF4.Dataset(ana_path)
    names = category_variables(b)
    if names != category_variables(a):
        sys.exit("the two restarts do not have the same per-category variables")
    a0, v0, s0 = (read(b, n) for n in EXTENSIVE)
    a1, v1, s1 = (read(a, n) for n in EXTENSIVE)
    ncat, shape = a0.shape[0], a0.shape[1:]
    grid = Grid(grid_path, shape)
    ocean, ocean3 = grid.ocean, grid.ocean[None]
    rep = Report(grid)
    print(f"budget  background {bkg_path}\n        analysis   {ana_path}")

    if incr_path:
        da, dh, dhs = read_increment(incr_path, shape, incr_names)
        zero = (np.abs(da) <= min_incr) & (np.abs(dh) <= min_incr) & (np.abs(dhs) <= min_incr)
        print(f"        increment  {incr_path}")
        print(f"  ocean cells with an increment above {min_incr:g}: concentration"
              f" {int(((np.abs(da) > min_incr) & ocean).sum())}, thickness"
              f" {int(((np.abs(dh) > min_incr) & ocean).sum())}, snow depth"
              f" {int(((np.abs(dhs) > min_incr) & ocean).sum())};"
              f" none: {int((zero & ocean).sum())}")
    else:
        da = dh = dhs = None
        zero = np.zeros(shape, dtype=bool)

    # --- (a) what changed, and where it should not have
    emptied = (a0 > 0) & (a1 == 0) & ocean3
    seeded = (a0 == 0) & (a1 > 0) & ocean3
    kept = (a0 > 0) & (a1 > 0) & ocean3
    changed_any = np.zeros(shape, dtype=bool)
    print("  cells changed, per variable (ocean / land / ocean without increment);"
          " +N: N more layers with the same counts:")
    empty0 = (a0 == 0) & ocean3
    table, tracers = {}, {}        # layers of one variable share a line when they agree
    for name in names:
        x0, x1 = read(b, name), read(a, name)
        diff = x0 != x1
        cell = diff.any(0)
        changed_any |= cell & ocean
        row = (f"{int((cell & ocean).sum()):8d} / {int((cell & ~ocean).sum()):6d}"
               f" / {int((cell & ocean & zero).sum())}")
        table.setdefault((name.rstrip("0123456789"), row), []).append(name)
        if name in EXTENSIVE:
            continue
        # surviving ice must keep its tracers; emptied categories must be reset
        t = tracers.setdefault(name.rstrip("0123456789"), dict(
            names=[], kept=0, step=0.0, stale=0, lo=np.inf, hi=-np.inf))
        t["names"].append(name)
        if (diff & kept).any():
            t["kept"] = max(t["kept"], int((diff & kept).sum()))
            t["step"] = max(t["step"], float(np.abs(x1 - x0)[diff & kept].max()))
        if seeded.any():
            t["lo"], t["hi"] = min(t["lo"], x1[seeded].min()), max(t["hi"], x1[seeded].max())
        if name == "Tsfcn":
            continue
        xe = x0[empty0]
        vals, cnt = np.unique(xe, return_counts=True) if xe.size else (np.zeros(1), np.ones(1))
        mode = vals[np.argmax(cnt)]
        if name.startswith("qsno"):
            stale = emptied & (x1 != 0) & (x1 != QSNO_NOSNOW)
        else:
            stale = emptied & (x1 != mode)
        t["stale"] = max(t["stale"], int(stale.sum()))
    for (_, row), members in table.items():
        label = members[0] if len(members) == 1 else f"{members[0]} +{len(members) - 1}"
        print(f"    {label:13s} {row}")
    if incr_path:
        rep.check("ocean cells changed although every increment is below the threshold",
                  changed_any & zero, None)
    print(f"  ocean cells changed: {int(changed_any.sum())};"
          f" categories emptied {int(emptied.sum())}, seeded {int(seeded.sum())}")
    with np.errstate(invalid="ignore", divide="ignore"):
        h0 = np.where(kept, v0 / np.where(a0 > 0, a0, 1), 0)
        h1 = np.where(kept, v1 / np.where(a1 > 0, a1, 1), 0)
        hs0 = np.where(kept, s0 / np.where(a0 > 0, a0, 1), 0)
        hs1 = np.where(kept, s1 / np.where(a1 > 0, a1, 1), 0)
    dthick = kept & (np.abs(h1 - h0) > 1e-10 * np.maximum(h0, 1e-3))
    dsnow = kept & (np.abs(hs1 - hs0) > 1e-10 * np.maximum(hs0, 1e-3))
    print(f"  surviving categories: {int(kept.sum())}; thickness changed on"
          f" {int(dthick.sum())}, snow depth changed on {int(dsnow.sum())}")
    print(f"  tracers (surviving categories changed, largest change / stale in the"
          f" {int(emptied.sum())} emptied categories / range on seeded ice):")
    for t in tracers.values():
        n = t["names"]
        label = n[0] if len(n) == 1 else f"{n[0]} +{len(n) - 1}"
        rng = f"{t['lo']:.6g} .. {t['hi']:.6g}" if seeded.any() else "-"
        print(f"    {label:13s} {t['kept']:8d}, {t['step']:.4g} / {t['stale']:8d} / {rng}")

    # --- (b) budget by hemisphere, category and background concentration
    e0, e1 = layer_energy(b, "qice", v0), layer_energy(a, "qice", v1)
    q0, q1 = layer_energy(b, "qsno", s0), layer_energy(a, "qsno", s1)
    conc0 = a0.sum(0)
    fields = (("area 1e3km2", a1 - a0, 1e9), ("ice km3", v1 - v0, 1e9),
              ("snow km3", s1 - s0, 1e9), ("ice heat EJ", e1 - e0, 1e18),
              ("snow heat EJ", q1 - q0, 1e18))
    result = {}
    for hemi, sel in (("north", grid.lat >= 0), ("south", grid.lat < 0)):
        w = grid.area * (sel & ocean)
        print(f"  {hemi}: change by category" + "".join(f"{k + 1:>11d}" for k in range(ncat))
              + "      total")
        for label, d, unit in fields:
            per = [(d[k] * w).sum() / unit for k in range(ncat)]
            result[(hemi, label)] = sum(per)
            print(f"    {label:13s}        " + "".join(f"{p:11.3f}" for p in per)
                  + f"{sum(per):11.3f}")
        # mean over the ice of the hemisphere: volume / area
        print(f"  {hemi}: mean over the ice (m)" + "".join(f"{k + 1:>11d}" for k in range(ncat))
              + "        all")
        area0, area1 = (a0 * w).sum((1, 2)), (a1 * w).sum((1, 2))
        for label, x0, x1 in (("thickness", v0, v1), ("snow depth", s0, s1)):
            vol0, vol1 = (x0 * w).sum((1, 2)), (x1 * w).sum((1, 2))
            with np.errstate(invalid="ignore", divide="ignore"):
                m0 = np.append(vol0 / area0, vol0.sum() / area0.sum())
                m1 = np.append(vol1 / area1, vol1.sum() / area1.sum())
            result[(hemi, label + " m")] = m1[-1] - m0[-1]
            for what, m in (("background", m0), ("change", m1 - m0)):
                print(f"    {label + ' ' + what:21s}"
                      + "".join(f"{x:11.5f}" if np.isfinite(x) else f"{'-':>11s}" for x in m))
        print(f"  {hemi}: ice volume change (km3) by background concentration,"
              " and the thickest category's part")
        for lo, hi in CONC_CLASSES:
            c = w * ((conc0 >= lo) & (conc0 < hi))
            dv = v1 - v0
            print(f"    {lo:4.2f}-{min(hi, 1):4.2f}: {(dv.sum(0) * c).sum() / 1e9:10.3f}"
                  f"   category {ncat}: {(dv[-1] * c).sum() / 1e9:10.3f}")
        # --- (c) asked against found
        if incr_path:
            act = np.abs(da) > min_incr
            asked_a = (np.where(act, da, 0) * w).sum() / 1e9
            room = np.where(act, np.clip(conc0 + da, 0, 1) - conc0, 0)   # 0 <= concentration <= 1
            print(f"  {hemi}: area asked {asked_a:.3f}, possible {(room * w).sum() / 1e9:.3f}"
                  f" (no ice to remove, or cell full), found"
                  f" {result[(hemi, 'area 1e3km2')]:.3f} (1e3 km2)")
            only_h = (np.abs(dh) > min_incr) & ~act
            if only_h.any():
                asked = (dh * conc0 * w * only_h).sum() / 1e9
                found = ((v1 - v0).sum(0) * w * only_h).sum() / 1e9
                print(f"  {hemi}: ice volume asked by the thickness increment {asked:.3f},"
                      f" found {found:.3f} (km3; cells without concentration increment)")
            only_s = (np.abs(dhs) > min_incr) & ~act
            if only_s.any():
                asked = (dhs * conc0 * w * only_s).sum() / 1e9
                found = ((s1 - s0).sum(0) * w * only_s).sum() / 1e9
                print(f"  {hemi}: snow volume asked by the snow increment {asked:.3f},"
                      f" found {found:.3f} (km3; cells without concentration increment)")
    rep.result = result
    print(f"  result: {'PASSED' if rep.failed == 0 else f'{rep.failed} check(s) FAILED'}")
    b.close()
    a.close()
    return rep


# ------------------------------------------------------------------------------
# selftest

def write_synthetic(path, grid_path, nj=8, ni=10, ncat=5, nilyr=7, seed=1):
    """A small valid restart with the production variable names, and its grid."""
    rng = np.random.default_rng(seed)
    bounds = cice_bounds(ncat)
    bounds[-1] = 12.0
    lat = np.repeat(np.linspace(-78, 78, nj)[:, None], ni, 1)
    lon = np.repeat(np.linspace(5, 355, ni)[None, :], nj, 0)
    ocean = np.ones((nj, ni), bool)
    ocean[:, 0] = False                                # one column of land
    with netCDF4.Dataset(grid_path, "w") as g:
        g.createDimension("nj", nj)
        g.createDimension("ni", ni)
        for name, val in (("TLAT", lat), ("TLON", lon), ("tarea", np.full((nj, ni), 1e9)),
                          ("tmask", ocean.astype(float))):
            g.createVariable(name, "f8", ("nj", "ni"))[:] = val
    shape = (ncat, nj, ni)
    has = (rng.random(shape) < 0.5) & ocean[None]
    has[:, 2, :] = False                               # one row of open water
    frac = rng.random(shape) * has
    aice = 0.95 * frac / np.maximum(frac.sum(0), 1e-30) * (frac.sum(0) > 0)
    lo, hi = bounds[:-1, None, None], bounds[1:, None, None]
    thick = lo + (0.1 + 0.8 * rng.random(shape)) * (hi - lo)
    vice = aice * thick
    snow = rng.random(shape) < 0.8
    vsno = aice * 0.2 * thick * snow
    occ = aice > 0
    var = {"aicen": aice, "vicen": vice, "vsnon": vsno,
           "Tsfcn": np.where(occ, -5.0 - 10 * rng.random(shape), -1.9) * ocean[None],
           "iage": occ * 1e6, "alvl": occ * 0.7, "vlvl": occ * 0.6,
           "apnd": occ * 0.1, "hpnd": occ * 0.05, "ipnd": occ * 0.0,
           "qsno001": np.where(occ, np.where(vsno > 0, 1.1 * QSNO_NOSNOW, QSNO_NOSNOW), 0.0),
           "smice001": 330.0 * ocean[None] * np.ones(shape),
           "smliq001": np.zeros(shape),
           "rhos001": 100.0 * ocean[None] * np.ones(shape),
           "rsnw001": 100.0 * ocean[None] * np.ones(shape)}
    for layer in range(1, nilyr + 1):
        var[f"sice{layer:03d}"] = occ * 3.0
        var[f"qice{layer:03d}"] = occ * -2.9e8
    with netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as ds:
        ds.createDimension("ni", ni)
        ds.createDimension("nj", nj)
        ds.createDimension("ncat", ncat)
        ds.createVariable("uvel", "f8", ("nj", "ni"))[:] = 0.0
        for name, val in var.items():
            ds.createVariable(name, "f8", ("ncat", "nj", "ni"))[:] = val
    return ocean


def edit(src, dst, changes):
    """Copy a restart and overwrite single values: {(name, k, j, i): value}."""
    with open(src, "rb") as f, open(dst, "wb") as g:
        g.write(f.read())
    with netCDF4.Dataset(dst, "a") as ds:
        for (name, k, j, i), value in changes.items():
            ds.variables[name][k, j, i] = value


def selftest():
    failures = []

    def expect(what, got, want):
        ok = got == want if not isinstance(want, float) else abs(got - want) < 1e-9
        print(f"SELFTEST {'ok  ' if ok else 'FAIL'} {what}: got {got}, expected {want}")
        if not ok:
            failures.append(what)

    b = cice_bounds(5)
    expect("category bounds", [round(float(x), 7) for x in b[:-1]],
           [0.0, 0.6445072, 1.3914335, 2.4701794, 4.5672879])

    with tempfile.TemporaryDirectory() as tmp:
        good, grid = os.path.join(tmp, "good.nc"), os.path.join(tmp, "grid.nc")
        write_synthetic(good, grid)
        with netCDF4.Dataset(good) as ds:
            aice = read(ds, "aicen")
            vice = read(ds, "vicen")
        occ = np.argwhere(aice > 0)
        emp = np.argwhere((aice == 0) & (np.arange(aice.shape[2])[None, None, :] > 0))
        k, j, i = (int(x) for x in occ[occ[:, 0] > 0][0])   # an occupied category above 1
        ke, je, ie = (int(x) for x in emp[0])
        dev_null = open(os.devnull, "w")
        stdout, sys.stdout = sys.stdout, dev_null

        rep = validate(good, grid)
        clean = rep.failed

        bad = os.path.join(tmp, "bad.nc")
        thin = 0.5 * cice_bounds(5)[k] * aice[k, j, i]
        edit(good, bad, {("vicen", k, j, i): thin,                # below its category
                         ("iage", ke, je, ie): 5.0,               # stale tracer, empty category
                         ("aicen", 0, 2, 3): -0.1,                # negative area, open water
                         ("alvl", 0, 4, 0): 1.0})                 # non-zero on land
        rep_bad = validate(bad, grid)

        # an "analysis": remove half of one category where the increment asks for it,
        # and touch one tracer in a cell without increment
        ana, incr = os.path.join(tmp, "ana.nc"), os.path.join(tmp, "incr.nc")
        occ2 = [tuple(int(x) for x in o) for o in occ if (o[1], o[2]) != (j, i)]
        k2, j2, i2 = occ2[0]
        edit(good, ana, {("aicen", k, j, i): 0.5 * aice[k, j, i],
                         ("vicen", k, j, i): 0.5 * vice[k, j, i],
                         ("Tsfcn", k2, j2, i2): -30.0})
        with netCDF4.Dataset(incr, "w") as ds:
            ds.createDimension("Time", 1)
            ds.createDimension("yaxis_1", aice.shape[1])
            ds.createDimension("xaxis_1", aice.shape[2])
            v = ds.createVariable("aice_h", "f8", ("Time", "yaxis_1", "xaxis_1"))
            d = np.zeros(aice.shape[1:])
            d[j, i] = -0.5 * aice[k, j, i]
            v[0] = d
        rep_bud = budget(good, ana, grid, incr)
        hemi = "north" if np.linspace(-78, 78, aice.shape[1])[j] >= 0 else "south"
        found_area = rep_bud.result[(hemi, "area 1e3km2")]
        found_vol = rep_bud.result[(hemi, "ice km3")]
        found_thick = rep_bud.result[(hemi, "thickness m")]
        rows = (np.linspace(-78, 78, aice.shape[1]) >= 0) == (hemi == "north")
        area_h, vol_h = aice[:, rows].sum(), vice[:, rows].sum()
        want_thick = ((vol_h - 0.5 * vice[k, j, i]) / (area_h - 0.5 * aice[k, j, i])
                      - vol_h / area_h)
        sys.stdout = stdout
        dev_null.close()

        expect("valid restart passes", clean, 0)
        expect("thickness fault found", rep_bad.counts["thickness below its category"], 1)
        expect("no other hard check fails", rep_bad.failed, 3)
        expect("stale tracer found", rep_bad.counts["iage: stale value in an empty category"], 1)
        expect("negative area found", rep_bad.counts["negative aicen"], 1)
        expect("land value found", rep_bad.counts["alvl: non-zero on land"], 1)
        expect("cell changed without increment", rep_bud.counts[
            "ocean cells changed although every increment is below the threshold"], 1)
        expect("area budget", found_area, float(-0.5 * aice[k, j, i]))
        expect("volume budget", found_vol, float(-0.5 * vice[k, j, i]))
        expect("mean thickness change", found_thick, float(want_thick))

    print("SELFTEST " + ("PASSED" if not failures else f"FAILED: {failures}"))
    return 1 if failures else 0


# ------------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    grid_help = ("grid file with TLAT, TLON, tarea, tmask (or lat, lon, area, mask2d);"
                 " without it every cell counts as ocean with area 1 m2")

    v = sub.add_parser("validate", help="check one restart")
    v.add_argument("restart")
    v.add_argument("--grid", help=grid_help)
    v.add_argument("--bounds", type=float, nargs="+",
                   help="lower bound of each category (m); default: CICE's formula")

    b = sub.add_parser("budget", help="compare an analysis restart with its background")
    b.add_argument("background")
    b.add_argument("analysis")
    b.add_argument("--grid", help=grid_help)
    b.add_argument("--increment", help="soca ice increment file")
    b.add_argument("--min-increment", type=float, default=1e-6,
                   help="increments at or below this count as zero (default 1e-6)")
    b.add_argument("--increment-names", nargs=3,
                   default=["aice_h", "hi_div_aice_h", "hs_div_aice_h"],
                   help="concentration, thickness and snow-depth variable names")

    sub.add_parser("selftest", help="check this tool on a synthetic restart")
    args = p.parse_args()

    if args.command == "selftest":
        return selftest()
    if args.command == "validate":
        rep = validate(args.restart, args.grid, args.bounds)
    else:
        rep = budget(args.background, args.analysis, args.grid, args.increment,
                     args.min_increment, tuple(args.increment_names))
    return 1 if rep.failed else 0


if __name__ == "__main__":
    sys.exit(main())
