"""
pu_analysis.py — the natural-avalanche record as a positive-unlabelled (PU) sample.

A zone-day with no recorded natural is *unlabelled*, not a confirmed
negative: a natural may have released unseen.  Every model in this project
therefore estimates P(recorded natural | load) = P(natural | load) ×
P(recorded | natural, conditions).  If the recording probability is constant,
ranking results (AUC, within-day AUC) are slightly conservative and rate
*ratios* are unbiased.  If it depends on conditions that also drive the
predictor (observers are out after storms), part of the skill could be
detection.

Field knowledge used here: naturals that reach US-6 are almost always found
(debris on the road has to be cleared), so road-reaching naturals are close
to a fully labelled class.  Naturals that stop mid-path are seen only when
someone looks.

1. Record composition — terminus (road vs mid-path) and date certainty of
   the natural zone-days, by stress class.
2. Tipping point (inverse-propensity weighting).  Suppose naturals in a
   low-detection class of zone-days are recorded with relative probability
   r (r = 1: as often as elsewhere).  Each recorded natural in that class
   stands for 1/r naturals.  For r = 1 … 0.05 recompute day AUC (72-h P99,
   24-h hotspot), within-day AUC, the release-rate ratio above 80 Pa vs below
   30 Pa, the logistic odds per +10 Pa and the Peirce-optimal threshold.
   Low-detection classes:
     below-threshold   hotspot stress (72-h margin_2nd) < 30 Pa
     quiet day         72-h new snow < 5 mm SWE (no storm → crews not out)
3. Cleaner subsets, where unlabelled ≈ negative:
     road-reaching     positives = naturals with debris on the road
                       (terminus BP or centre-line depth > 0); zone-days
                       with other naturals, or no terminus, are dropped;
                       to 2021-05-04 (terminus not recorded after that)
     observer days     control day or the day after, 2009–2021
     known date        positives = naturals with a known date; zone-days
                       with estimated-date naturals dropped
   with path picking for the shear margin and for normal stress (the
   prediction-5 test) where the stress-variant runs exist.

Usage:  python src/pu_analysis.py --site sisters
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline import SITES, FIGURES          # noqa: E402

rng = np.random.default_rng(20261122)
CTRL_TRIGGERS = ['AA', 'AB', 'AE', 'AH', 'AL', 'AP', 'AX']
R_GRID = [1.0, 0.5, 0.33, 0.2, 0.1, 0.05]


def season_of(d):
    return d.year + (1 if d.month >= 10 else 0)


# ── weighted metrics (weights on positives only; negatives weight 1) ─────────
def wauc(x, y, w=None):
    pos, neg = x[y == 1], np.sort(x[y == 0])
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    wp = np.ones(len(pos)) if w is None else w[y == 1]
    below = np.searchsorted(neg, pos, 'left'); upto = np.searchsorted(neg, pos, 'right')
    score = (below + 0.5 * (upto - below)) / len(neg)
    return float((wp * score).sum() / wp.sum())


def within(d, col, w=None):
    """Within-day AUC on natural days, days weighted by their positives' weight."""
    w = np.ones(len(d)) if w is None else w
    d = d.assign(_w=w)
    vals, wts = [], []
    for _, g in d[d.day.isin(d.loc[d.natural == 1, 'day'])].groupby('day'):
        if g.natural.sum() and (g.natural == 0).sum():
            y = g.natural.values
            vals.append(wauc(g[col].values, y, g._w.values)); wts.append(g._w.values[y == 1].sum())
    return float(np.average(vals, weights=wts)) if vals else np.nan


def metrics(d, w=None):
    y = d.natural.values
    w = np.ones(len(d)) if w is None else w
    wy = w * y
    lo, hi = d.m72.values < 30, d.m72.values >= 80
    r_lo = wy[lo].sum() / lo.sum() * 1000; r_hi = wy[hi].sum() / hi.sum() * 1000
    X = sm.add_constant(np.clip(d.m72.values, 0, None) / 10)
    # weighted logit as a binomial GLM: positives carry weight w
    fit = sm.GLM(y, X, family=sm.families.Binomial(), var_weights=np.where(y == 1, w, 1.0)).fit()
    grid = np.unique(np.round(np.geomspace(5, 400, 60), 1))
    pss = []
    for t in grid:
        hot = d.m72.values > t
        H = wy[hot].sum() / wy.sum(); F = (hot & (y == 0)).sum() / (y == 0).sum()
        pss.append(H - F)
    k = int(np.nanargmax(pss))
    return dict(naturals=int(y.sum()), eff_naturals=round(float(wy.sum()), 1),
                AUC_72h_P99=round(wauc(d.p99.values, y, w), 3), AUC_24h_hot=round(wauc(d.m24.values, y, w), 3),
                AUC_72h_hot=round(wauc(d.m72.values, y, w), 3),
                within_P99=round(within(d, 'p99', w), 3),
                rate_lt30=round(r_lo, 2), rate_ge80=round(r_hi, 2),
                ratio=round(r_hi / r_lo, 1) if r_lo > 0 else np.inf,
                odds_per_10Pa=round(float(np.exp(fit.params[1])), 2),
                best_t_Pa=grid[k], PSS=round(pss[k], 2))


def boot_auc(d, col, w, n):
    by_s = {s: np.flatnonzero(d.season.values == s) for s in d.season.unique()}
    seasons = np.array(list(by_s)); x = d[col].values; y = d.natural.values
    out = []
    for _ in range(n):
        ii = np.concatenate([by_s[s] for s in rng.choice(seasons, len(seasons))])
        if y[ii].sum() >= 3:
            out.append(wauc(x[ii], y[ii], w[ii]))
    return np.percentile(out, [2.5, 97.5])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--site', default='sisters', choices=list(SITES))
    ap.add_argument('--n-boot', type=int, default=1000)
    a = ap.parse_args()
    cfg = SITES[a.site]; slug = cfg['name'].lower().replace(' ', '_')
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)

    # ── zone-day table: 72-h P99 and hotspot, 24-h hotspot, normal-stress P99
    zd = pd.read_csv(FIGURES / f'{slug}_zone_day_stress.csv', parse_dates=['day'])
    w72 = zd[zd.scenario == '72h window'].set_index(['day', 'zone'])
    w24 = zd[zd.scenario == '24h window'].set_index(['day', 'zone'])
    d = w72[['natural', 'margin_p99', 'margin_2nd', 'swe_new_mm']].rename(
        columns={'margin_p99': 'p99', 'margin_2nd': 'm72'})
    d['m24'] = w24['margin_2nd']
    fn = FIGURES / f'{slug}_st_normal_zone_day_stress.csv'
    if fn.exists():
        n = pd.read_csv(fn, parse_dates=['day']); n = n[n.scenario == '72h window'].set_index(['day', 'zone'])
        d['p99_normal'] = n['margin_p99']
    d = d.reset_index(); d['season'] = d.day.map(season_of)

    # ── natural records: terminus and date certainty per zone-day ────────────
    av = pd.read_csv(cfg['avalanche_csv'], dtype=str)
    for c in ('Trigger', 'Type', 'Elev', 'HW Path', 'Terminus', 'Date Known', 'Center Line Depth'):
        av[c] = av[c].fillna('').str.strip()
    path2zone = {v: k.replace(cfg['sz_dem_suffix'], '') for k, v in cfg['sz_avi_path_map'].items()}
    nat = av[av['HW Path'].str.contains(cfg['avalanche_filter']) & (av.Trigger == 'N') & av.Type.isin(['HS', 'SS'])]
    nat = nat.assign(day=pd.to_datetime(nat['Date'], format='mixed').dt.normalize(),
                     zone=nat['HW Path'].map(path2zone))
    depth = pd.to_numeric(nat['Center Line Depth'], errors='coerce')
    nat['road'] = np.where(nat.Terminus.isin(['BP']) | (depth > 0), 1.0,
                           np.where(nat.Terminus.isin(['MP', 'TP']) | (depth == 0), 0.0, np.nan))
    nat['known'] = (nat['Date Known'] == 'Known').astype(float)
    tag = nat.groupby(['day', 'zone']).agg(road=('road', 'max'), known=('known', 'max')).reset_index()
    d = d.merge(tag, on=['day', 'zone'], how='left')
    nd = d[d.natural == 1]
    print(f"{len(d)} zone-days, {len(nd)} natural zone-days, {d.season.nunique()} seasons\n")

    # ── 1. Composition ────────────────────────────────────────────────────────
    nd = nd.assign(stress=pd.cut(nd.m72, [0, 30, 80, np.inf], right=False,
                                 labels=['< 30 Pa', '30–80 Pa', '≥ 80 Pa']),
                   terminus=nd.road.map({1.0: 'road', 0.0: 'mid/top path'}).fillna('not recorded'),
                   date=nd.known.map({1.0: 'known', 0.0: 'estimated'}).fillna('?'))
    comp = pd.crosstab([nd.terminus, nd.date], nd.stress, margins=True)
    print("1. Natural zone-days by terminus, date certainty and hotspot stress (72 h):")
    print(comp.to_string()); print()

    # ── 2. Tipping point ──────────────────────────────────────────────────────
    classes = {'below-threshold (hotspot < 30 Pa)': d.m72.values < 30,
               'quiet day (72-h new snow < 5 mm SWE)': d.swe_new_mm.values < 5}
    rows = []
    for cname, low in classes.items():
        for r in R_GRID:
            w = np.where(low & (d.natural.values == 1), 1 / r, 1.0)
            m = metrics(d, w)
            ci = boot_auc(d, 'p99', w, a.n_boot); ci24 = boot_auc(d, 'm24', w, a.n_boot)
            rows.append(dict(low_detection=cname, r=r, **m,
                             AUC_72h_P99_CI=f'{ci[0]:.2f}–{ci[1]:.2f}', AUC_24h_CI=f'{ci24[0]:.2f}–{ci24[1]:.2f}'))
    tip = pd.DataFrame(rows)
    print("2. Tipping point: naturals in the low-detection class recorded with relative probability r")
    print(f"   ({int(((d.m72 < 30) & (d.natural == 1)).sum())} recorded naturals below 30 Pa, "
          f"{int(((d.swe_new_mm < 5) & (d.natural == 1)).sum())} on quiet days)")
    cols = ['low_detection', 'r', 'eff_naturals', 'AUC_72h_P99', 'AUC_72h_P99_CI', 'AUC_24h_hot', 'AUC_24h_CI',
            'AUC_72h_hot', 'within_P99', 'rate_lt30', 'rate_ge80', 'ratio', 'odds_per_10Pa', 'best_t_Pa', 'PSS']
    print(tip[cols].to_string(index=False)); print()

    # ── 3. Cleaner subsets ────────────────────────────────────────────────────
    end = pd.Timestamp(cfg.get('control_records_end', '2021-05-04'))
    ctrl_raw = av[av['HW Path'].str.contains(cfg['avalanche_filter']) & av.Trigger.isin(CTRL_TRIGGERS)]
    ctrl_days = set(pd.to_datetime(ctrl_raw['Date'], format='mixed').dt.normalize())
    ctrl = ctrl_days | {x + pd.Timedelta(days=1) for x in ctrl_days}
    early = d[d.day <= end]
    # a path shot to a slab by control that day or the day before cannot also
    # release naturally: on those zone-days "no natural" means pre-empted
    cs = ctrl_raw[ctrl_raw.Type.isin(['HS', 'SS'])]
    cs_keys = set(zip(pd.to_datetime(cs['Date'], format='mixed').dt.normalize(), cs['HW Path'].map(path2zone)))
    pre = np.array([(dy, z) in cs_keys or (dy - pd.Timedelta(days=1), z) in cs_keys
                    for dy, z in zip(early.day, early.zone)])
    obs = early.day.isin(ctrl).values
    print(f"Observer days: control slab on the same path that day or the day before on "
          f"{pre[obs].mean():.0%} of zone-days ({pre[obs & (early.m72.values < 30)].mean():.0%} below 30 Pa, "
          f"{pre[obs & (early.m72.values >= 80)].mean():.0%} at ≥ 80 Pa)\n")
    subsets = {
        'all zone-days, 2009–2026': d,
        'all zone-days, 2009–2021': early,
        'road-reaching naturals only, 2009–2021': early[(early.natural == 0) | (early.road == 1)],
        'mid/top-path naturals only, 2009–2021': early[(early.natural == 0) | (early.road == 0)],
        'observer days (control day or day after), 2009–2021': early[obs],
        'observer days, pre-empted paths removed': early[obs & ~pre],
        'observer days, pre-empted removed, without 2019-11-30': early[obs & ~pre & (early.day != '2019-11-30').values],
        'other days, 2009–2021': early[~obs],
        'known-date naturals only, 2009–2026': d[(d.natural == 0) | (d.known == 1)],
    }
    rows = []
    for sname, s in subsets.items():
        m = metrics(s)
        ci = boot_auc(s, 'p99', np.ones(len(s)), a.n_boot) if m['naturals'] >= 3 else (np.nan, np.nan)
        row = dict(subset=sname, zone_days=len(s), **m, AUC_72h_P99_CI=f'{ci[0]:.2f}–{ci[1]:.2f}')
        if 'p99_normal' in s:
            row['within_P99_normal'] = round(within(s, 'p99_normal'), 3)
            row['AUC_72h_P99_normal'] = round(wauc(s.p99_normal.values, s.natural.values), 3)
        rows.append(row)
    sub = pd.DataFrame(rows)
    print(f"3. Subsets where unlabelled ≈ negative ({len(ctrl_days)} control days to {end.date()})")
    cols = ['subset', 'zone_days', 'naturals', 'AUC_72h_P99', 'AUC_72h_P99_CI', 'AUC_24h_hot', 'AUC_72h_hot',
            'within_P99', 'within_P99_normal', 'rate_lt30', 'rate_ge80', 'ratio', 'odds_per_10Pa', 'best_t_Pa', 'PSS']
    print(sub[[c for c in cols if c in sub]].to_string(index=False))

    comp.to_csv(FIGURES / f'{slug}_pu_composition.csv')
    tip.to_csv(FIGURES / f'{slug}_pu_tipping_point.csv', index=False)
    sub.to_csv(FIGURES / f'{slug}_pu_subsets.csv', index=False)
    print(f"\nSaved: {slug}_pu_composition.csv, {slug}_pu_tipping_point.csv, {slug}_pu_subsets.csv")


if __name__ == '__main__':
    main()
