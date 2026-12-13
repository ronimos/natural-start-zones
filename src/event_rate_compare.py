"""
event_rate_compare.py — hourly stress on released vs non-released paths in the same storms.

Reads figures/<slug>_event_stress_timeline.csv (from event_stress_timeline.py)
and compares, for each storm with a timed natural, the paths that released
with the paths that did not, over the same hours (release note §3.4):
  - median hotspot stress at −24 / −12 / −6 / 0 / +6 h
  - share of the 24-h stress added in the last 12 h
  - paths still rising in the last 3 h, and loading faster in the last 6 h
  - within-storm AUC of the stress level and of loading rates
  - hours from the fastest hourly increase to release
  - time from loading onset (> 5 Pa) to release vs stress at release

Usage:  python src/event_rate_compare.py --site sisters
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pipeline import SITES, FIGURES          # noqa: E402


def per_path(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (ep, zone), g in d.groupby(['episode', 'zone']):
        s = g.set_index('hour').stress_2nd.sort_index()
        rel = bool(g.released.any())
        t0 = float(g.release_hour.dropna().iloc[0]) if rel else 0.0
        at = lambda h: float(s.reindex([h], method='nearest').iloc[0])   # noqa: E731
        onset = s[s > 5].index.min()
        inc = s.diff().loc[t0 - 24:t0]
        rows.append(dict(
            episode=ep, zone=zone, released=rel,
            s_m24=at(t0 - 24), s_m12=at(t0 - 12), s_m6=at(t0 - 6), s0=at(t0), s_p6=at(t0 + 6),
            rate_3h=(at(t0) - at(t0 - 3)) / 3, rate_6h=(at(t0) - at(t0 - 6)) / 6,
            rate_12_6h=(at(t0 - 6) - at(t0 - 12)) / 6,
            onset_lag_h=t0 - onset if pd.notna(onset) and onset <= t0 else np.nan,
            h_since_max_rate=t0 - inc.idxmax() if inc.max() > 0 else np.nan))
    return pd.DataFrame(rows)


def within_storm_auc(x: pd.DataFrame, col: str) -> float:
    vals = []
    for _, g in x.groupby('episode'):
        a, b = g.loc[g.released, col].values, g.loc[~g.released, col].values
        if len(a) and len(b):
            vals.append(np.mean([(ai > bj) + 0.5 * (ai == bj) for ai in a for bj in b]))
    return float(np.mean(vals))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--site', default='sisters', choices=list(SITES))
    a = ap.parse_args()
    slug = SITES[a.site]['name'].lower().replace(' ', '_')
    d = pd.read_csv(FIGURES / f'{slug}_event_stress_timeline.csv')
    x = per_path(d)

    print(f"{d.episode.nunique()} storms; {x.released.sum()} released paths, {(~x.released).sum()} others\n")
    for rel, g in x.groupby('released'):
        ok = g.s0 > 5
        print('released' if rel else 'not released', f'(n = {len(g)})')
        print('  median stress −24/−12/−6/0/+6 h:',
              g[['s_m24', 's_m12', 's_m6', 's0', 's_p6']].median().round(1).tolist())
        print(f'  share of 24-h stress in last 12 h: {((g.s0 - g.s_m12) / g.s0)[ok].median():.2f}')
        print(f'  rising > 1 Pa in last 3 h: {(g.rate_3h * 3 > 1).sum()} of {len(g)}')
        print(f'  faster in last 6 h than the 6 h before: {(g.rate_6h > g.rate_12_6h).mean():.2f}')
        print(f'  stress added in 6 h after release time: {(g.s_p6 - g.s0).median():.1f} Pa')
    print('\nwithin-storm AUC (released vs other paths):')
    for c in ('s0', 'rate_3h', 'rate_6h', 'rate_12_6h'):
        print(f'  {c:12s} {within_storm_auc(x, c):.2f}')
    r = x[x.released]
    print(f"\nfastest hourly increase before release: median {r.h_since_max_rate.median():.0f} h "
          f"(range {r.h_since_max_rate.min():.0f}–{r.h_since_max_rate.max():.0f})")
    rho, p = spearmanr(r.onset_lag_h, r.s0, nan_policy='omit')
    print(f"onset (> 5 Pa) to release vs stress at release: rho = {rho:.2f}, p = {p:.3f} "
          "(confounded by the 24-h window)")
    x.round(2).to_csv(FIGURES / f'{slug}_event_rate_compare.csv', index=False)


if __name__ == '__main__':
    main()
