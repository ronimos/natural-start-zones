# Natural Slab Release on the Seven Sisters: Threshold, Loading Rate and the Shear Question
### When paths release naturally, and how the weak-layer crack behind a natural slab avalanche might start — internal research note (November 2026)

> *About this document: written by Ron Simenhois with the help of Claude (Anthropic's AI assistant), which was also used to write much of the analysis code. The hypothesis, field knowledge and interpretation are the author's, and results were reviewed by the author. A plain-language overview of the project is in the [README](../README.md).*

This is the second of two notes. The [companion note](terrain_analysis_report.md) covers which paths release and why: data, terrain, the wind-loading and stress model, and the storm-by-storm test. This note uses that model to ask **when** the paths release and what that says about **how** a natural slab starts.

---

## Foreword — can the weak-layer crack under a natural slab avalanche start in shear?

Skier-triggered slabs are thought to start as a mixed-mode *anticrack*: a local, fast overload collapses the weak layer and the collapse propagates (Heierli et al. 2008; Gaume et al. 2018). The question behind this note is whether the weak-layer crack under a natural slab avalanche can start differently — as a **slow shear failure** under storm loading, in the way laboratory frictional ruptures nucleate (Gvirtzman et al. 2025). The aim is to test whether this is a feasible explanation, not to rule out the anticrack picture; the two may combine, with slow shear nucleation followed by collapse during propagation.

**The proposed sequence.**
1. Where local shear stress passes a weak-layer threshold τ_thresh, a patch starts to fail and grows slowly. The paper puts the time to fast rupture at T ≈ α / (τ − τ_thresh), so it shortens as the excess stress grows.
2. While it is small, the patch is confined and its growth is controlled by the stress threshold. Once it reaches the critical crack length, classical fracture mechanics take over and the crack runs. Confinement therefore matters only in the nucleation phase, not for the whole failure. Fast propagation can still involve weak-layer collapse, and on steep slopes it can become supershear (Trottet et al. 2022). How a slab *starts* and how the crack *propagates* are separate questions.
3. Sintering competes with growth. A weak layer heals while the patch grows, so release needs loading to outpace healing. Rapid loading raises τ − τ_thresh quickly and shortens T. A patch whose edges keep moving also meets fresh, unsintered contacts. Both favour release during fast loading, consistent with the field rule that 30 cm in one day is far worse than 10 cm a day for three days.

**What the Sisters data show — consistent with this picture:**
- Natural releases are rare at low added stress, and the release rate keeps rising as the added stress grows (§3.1). The record does not give a usable threshold value. The model gives only the stress added by recent loading, not the total stress on the weak layer or its strength, and the added stress on natural days is widely spread.
- The last 24 h of loading carry the timing signal; older load adds nothing (§3.3). This fits older load having strengthened by sintering.
- In all 26 releases with a recorded time, loading was still going on, by snowfall or wind transport, mostly within hours of release. None released after loading had clearly stopped (§3.4). Paths in the same storms that did not release show the same hourly stress build-up, so this describes the storms rather than what set off the release.
- They were cold, dry storm releases (−4 to −19 °C), not warming events.
- These results hold when days without a recorded natural are treated as unlabelled rather than as confirmed negatives (§3.6).

**What timing alone cannot show.** None of the above tells shear initiation from collapse initiation. On a given cell, shear and normal stress both scale with the same load, so any threshold model — a collapse-driven one included — predicts a threshold, a rate rising with the excess, and release during loading.

**What the normal-stress test adds (§3.5).** The only thing that separates the two is how the load is weighted across slopes: shear stress grows with slope, normal stress shrinks. The model was rerun with normal stress (g·SWE·cos²θ) in place of the shear margin, everything else unchanged.
- **Timing is the same either way** (day AUC 0.75–0.76 at 72 h, 0.83–0.84 at 24 h): *when* a path releases is set by the load, whatever it is weighted by.
- **Picking the path is better with shear.** On natural days, normal stress picks the released path less well (within-day AUC 0.66 vs 0.74, bootstrap p ≈ 0.02–0.06), and its zone pattern fits worse (ρ 0.56 vs 0.82; it expects 3.5 naturals on Sister #2, which had 1). Shear stress without friction does as well as the shear margin, so it is the shear weighting, not the friction angle, that matters.
- So the data favour **shear stress, not normal load, as what decides where a natural releases**. That is consistent with shear-driven nucleation, but it doesn't prove it: shear also drives the slab to slide once the weak layer has failed, however the failure began. The effect is modest and rests on 32 natural days.

**Tests that could tell the two apart further:**
- **Excess stress vs time to release.** Slow shear nucleation predicts that larger excess stress shortens the delay to release. This needs more releases with accurate times.
- **Field observation.** Bed-surface and crown geometry of naturals vs skier-triggered slabs, or seismic and acoustic monitoring for slow precursors in a start zone.

---

## Summary

- **The release rate rises with added stress, but the record gives no usable threshold value.** Naturals are ~20× more frequent on the most heavily loaded 11 % of zone-days (hotspot stress ≥ 80 Pa) than on the least loaded half (< 30 Pa), and the odds rise by about 20 % per 10 Pa. Only 3 of 32 natural days fall in the least loaded half. Per-path counts of heavily loaded days rank like natural counts (ρ = 0.82 at any cut from 15 to 140 Pa). The added stress on natural days is wide (68 ± 34 Pa, P10–P90 32–112 Pa) and overlaps the other days (37 ± 33 Pa), and the best-separating cut-off sits anywhere on a flat skill plateau from ~25 to 70 Pa. The number is also only an increment, on top of an existing slab stress of roughly 0.5–2 kPa and an unknown strength. So it isn't the paper's τ_thresh and doesn't carry over to other snowpacks. Heavy loading is close to necessary but far from sufficient (0.2–0.6 % of heavily loaded zone-days have a recorded release, a lower bound since some naturals go unseen; §3.6). Weak-layer state, which is not in the model, is the likely missing factor.
- **The last 24 hours of loading carry the timing signal.** Stress from the release day's load predicts natural days better (AUC 0.83; 0.86 with known-date events) than the 72-h load (0.76), and once it is known the earlier 48 h add nothing. At equal 72-h stress, loading concentrated in one day looks ≈ 3× worse than spread loading, but that is not significant (p = 0.2).
- **Timed releases happen during loading, but the hourly stress adds little.** Wind transport or snowfall was going on before all 26 timed releases. The modelled hotspot stress on released paths builds up the same way as on the paths in the same storms that did not release (still rising at release in 69 % vs 70 %), and loading rate picks the path no better than the stress level (§3.4, anecdotal).
- **Shear stress, not normal stress, picks the path.** Replacing the shear margin with normal stress leaves day prediction unchanged (AUC ≈ 0.75) but worsens path picking (within-day AUC 0.74 → 0.66) and the per-path pattern (ρ 0.82 → 0.56). Consistent with shear-driven nucleation, not proof of it (§3.5).
- **The results survive treating the record as positive-unlabelled.** A day without a recorded natural is not a confirmed day without one, and naturals are seen mostly when observers are out. The rising rate and day skill would disappear only if naturals on lightly loaded days were recorded about 10× less often than on loaded days. Naturals that reached the road, the class that is almost always found, show the relation *more* strongly (AUC 0.78, none in the least loaded half of zone-days). Path picking, including the shear vs normal test, compares paths on the same day and is largely immune (§3.6).
- **Larger naturals follow higher hotspot stress, weakly.** Median hotspot stress rises from 39 Pa (D1) to 69 Pa (D1.5) and 93 Pa (D2); ρ = 0.32 with D size (p = 0.07), 0.43 (p = 0.015) without one wind-loaded D2.5 outlier.

---

## 1. Framework

**Inspiration.** Gvirtzman, Kammer, Adda-Bedia & Fineberg (2025), *How frictional ruptures and earthquakes nucleate and evolve* (Nature 637, 369–374), show in laboratory friction experiments that rupture nucleation is governed by a **local stress threshold**: a slowly expanding patch starts wherever the local shear stress exceeds τ_thresh, and its time to dynamic rupture shortens as the excess stress grows (T ≈ α / (τ − τ_thresh)), so the nucleation rate scales with τ − τ_thresh. The paper does not discuss snow; the application to slabs is this project's analogy. *(An earlier version of this note mis-cited the paper as a snow-avalanche study; that is corrected here.)*

**Stress margin.** As in the [companion note](terrain_analysis_report.md), the weak-layer stress margin is g·SWE·cos²θ·(tanθ − μ), μ = tan 30°, with load = station snowfall + MicroMet wind deposition and cells near forest excluded. A cell's stress is the margin *added* by recent loading. The **hotspot stress** of a path is its 2nd-highest cell — a patch of ≥ 2 cells, about critical-crack-length scale.

**What the added stress can and cannot measure.** In the paper, τ_thresh is the local stress at which a given interface starts to fail, so it is compared with the *total* local stress. The model here sees only the increment from the last 24–72 h of loading. The stress already on the weak layer is much larger: a 0.5–1.5 m slab of 200–300 kg/m³ on a 38–45° slope puts about 0.5–2 kPa of shear on it, so a 30–70 Pa increment is a few percent. That existing stress, and the weak layer's strength, change from path to path and from season to season, and neither is known. The added stress can therefore rank days and paths against each other: more loading means a release is more likely. But a fitted cut-off in pascals has no fixed relation to τ_thresh and can't carry over to another snowpack. The tests below use the added stress as a ranking variable and look at the *shape* of the release rate against it, not at a threshold value.

---

## 2. Methods

### 2.1 Release rate vs added stress, and avalanche size

A zone has a **hotspot day** at threshold t when its 2nd-highest cell stress margin (72-h load) exceeds t — a patch of ≥ 2 cells, about critical-crack-length scale. Scanning t from 5 to 400 Pa gives the hit rate H = P(hotspot | natural day), the false-alarm rate F = P(hotspot | other days) and the Peirce skill H − F; the threshold maximising it, with a season-block bootstrap CI, shows how sharp any cut-off is. It is not an estimate of τ_thresh: the stress is the margin *added* by the last 72 h of loading, an increment on an unknown existing stress (§1). It is also expressed as the equivalent new SWE on a 45° slope, t / (g·cos²θ·(tanθ − μ)). Release rates are tabulated by hotspot-stress bin, with a logistic trend. Avalanche size (destructive D and relative R) is compared with the release day's hotspot stress, area above the P95 stress threshold, new snow and wind deposition (Spearman, permutation p).

### 2.2 Loading windows

Field experience says rapid loading is far worse than the same load spread over days (30 cm in one day vs 10 cm a day for three days). In the nucleation picture, a patch grows for T ≈ α / (τ − τ_thresh) before dynamic rupture; fast loading raises τ − τ_thresh quickly, shortening T and leaving less time for the weak layer to strengthen by sintering (and an expanding patch keeps exposing fresh, unsintered contacts). The model was rerun with 24- and 48-h loading windows and with the stress from each single day's load (`src/loading_rate.py`).

### 2.3 Hour-by-hour stress before timed releases

26 Sisters natural slabs have a recorded release time, in 21 storms. 9 records are flagged in the CAIC highway export (3 known, 6 estimated). 17 come from the 2020–2026 export, which gives times but leaves the flag empty; many are to the minute and look observed. One estimated-date record at 12:00 AM is a placeholder and was dropped. For each event, the model was rerun hour by hour from 24 h before release to 6 h after (`src/event_stress_timeline.py`). Load is station snowfall (LBAC2, 3-h median) plus MicroMet wind deposition, with the same winds, thresholds and transport as the [companion note](terrain_analysis_report.md) (§4.3). The stress is the 2nd-highest cell in each start zone, as in §2.1. The CALVP and LBAC2 station records around each release were checked as well. Released paths are compared with the paths in the same storms that did not release, over the same hours (`src/event_rate_compare.py`).

---

## 3. Results

### 3.1 How does the release rate depend on added stress?

**Natural days carry more added stress, but the spread is wide.** Hotspot stress (72-h loading) on the 32 natural zone-days is 68 ± 34 Pa (median 70, P10–P90 32–112 Pa). On the other 16,093 zone-days it is 37 ± 33 Pa (median 29, P10–P90 2–83 Pa). The two distributions overlap heavily, so a mean or a single cut-off says little about any one day.

**No sharp threshold.** Scanning cut-offs, Peirce skill peaks at ≈ 30 Pa (hit rate 0.91, false-alarm rate 0.50, skill 0.41). But the skill curve is flat from ~25 to 70 Pa (bootstrap 95 % CI of the peak 26–67 Pa), and at 30 Pa a path is "above" it on about half of all winter days. As argued in §1, even a sharper cut-off would be an increment on an unknown existing stress and strength, not τ_thresh. The 30 Pa value is used below only as a bin edge: below it lie the least loaded half of zone-days.

| Hotspot stress (72-h added) | Share of zone-days | Zone-days | Naturals | per 1,000 zone-days (95 % CI) |
|---|---|---|---|---|
| < 30 Pa (least loaded half) | 51 % | 8,184 | 3 | 0.4 (0.1–1.1) |
| 30–80 Pa | 38 % | 6,144 | 16 | 2.6 (1.5–4.2) |
| ≥ 80 Pa (most loaded) | 11 % | 1,797 | 13 | 7.2 (3.9–12.3) |

**The release rate rises with added stress.** Naturals are rare on the least loaded half of zone-days, and about 20 times more frequent on the most loaded 11 %. A logistic trend gives +20 % odds of a natural per additional 10 Pa (95 % CI 12–28 %; zone-days treated as independent, so the interval is optimistic). Finer bins tell the same story with more noise (30–45 Pa: 3.4, 45–60 Pa: 1.6, 60–80 Pa: 2.5 per 1,000). This is the shape the local-threshold picture of Gvirtzman et al. (2025) predicts, with releases rare at low stress and a rate growing with the excess. It is also what any failure model would predict where more load means more failures, so it is a consistency check, not a discriminating test.

| Path | Zone-days / season with hotspot stress > 30 Pa | Natural days | Naturals on such a day |
|---|---|---|---|
| Sister #6 | 133 | 8 | 8 of 8 |
| Sister #3 | 122 | 12 | 11 of 12 |
| Sister #1 | 117 | 8 | 7 of 8 |
| Sister #4 | 79 | 3 | 3 of 3 |
| Sister #2 | 50 | 1 | 0 of 1 |

- **Paths rank the same at any cut-off.** Per-path counts of heavily loaded days rank like the natural counts (ρ = 0.82 for any cut from 15 to 140 Pa). The 30 Pa column is one example; the ranking, not the value, is the result.
- **Heavy loading is close to necessary but far from sufficient.** 29 of 32 naturals came on a day their path was in the upper half of added stress. Only 0.2–0.6 % of such days produce a recorded natural. Because some naturals go unseen, this is a lower bound (§3.6).

Why heavy loading is not sufficient: (1) the release depends on the weak layer's state and the existing slab stress, neither of which is in the model, and that is probably the main missing factor; (2) control missions are fired on the most heavily loaded days and remove slabs before they can release naturally; (3) the stress counts only the last 72 h of loading; (4) some naturals on loaded days go unrecorded, so the true fraction is higher (§3.6).

**Control missions cannot be treated as simple censoring.** Of the 15 natural zone-days in 2009–2021 (control records end 2021-05-04), 10 fall on a control day or the day after. Crews go out after storms — when natural cycles happen — and that is also when observers are on site to see and log naturals. Removing control days therefore removes most of the naturals too (the remaining 5 all fall on hotspot days, H = 1.0, but that is too few to interpret). This also suggests the natural record is tied to observer presence: naturals between missions are likely logged late, with estimated dates, or not at all. §3.6 tests how far this could bias the results by treating the record as positive-unlabelled.

![Threshold analysis](../figures/seven_sisters_threshold_analysis.png)

*Figure 1. Left: hit rate, false-alarm rate and Peirce skill against a cut-off in added stress margin (72-h loading; top axis: equivalent new SWE on a 45° slope). The grey band is the bootstrap 95 % CI of the skill peak. The curve is flat across it, so no sharp threshold is visible. Right: zone-days per season with hotspot stress above 30 Pa (the upper half of added stress) and natural slab days per path (labels: naturals on such a day / all naturals). The ranking is the same for any cut from 15 to 140 Pa.*

### 3.2 Avalanche size

| | Hotspot stress | Area above 44 Pa | 72-h new snow |
|---|---|---|---|
| D1 (n = 8) | 39 Pa | 2 m² | 8 mm |
| D1.5 (n = 17) | 69 Pa | 88 m² | 9 mm |
| D2 (n = 6) | 93 Pa | 248 m² | 21 mm |
| D2.5 (n = 1) | 34 Pa | 0 m² | 0 mm |

*Medians on the release day.*

Larger naturals follow higher hotspot stress and more stressed area, but weakly: Spearman ρ with D size = 0.32 for hotspot stress (permutation p = 0.07), 0.24 for stressed area (p = 0.19) and 0.27 for new snow (p = 0.13); wind deposition alone shows no relation. The single D2.5 event — 2021-01-24 on Sister #6, a hard slab after WSW winds to 28 mph with almost no new snow, from a coordinate-assigned record with an estimated date — is the model's largest miss (34 Pa); without it, ρ = 0.43 for hotspot stress (p = 0.015) and 0.39 for new snow (p = 0.03). That event looks like wind loading the saltation-only model under-represents. Gvirtzman et al. (2025) would predict that nucleation follows local excess stress while size follows the extent of stressed slab; hotspot stress and stressed area are driven by the same loading and are strongly correlated here, so these data cannot separate the two. Size also depends on the path itself (median D1 on Sister #1, D2 on Sister #4), and the size classes are coarse.

### 3.3 Loading rate: does the last 24 h matter?

| Load (2nd-highest-cell stress margin) | AUC, all zone-days (95 % CI) | AUC, known-date events only (26) | Within-day AUC (path picking) |
|---|---|---|---|
| **24-h window (release day)** | **0.83 (0.74–0.90)** | **0.86** | 0.71 |
| 48-h window | 0.81 (0.73–0.87) | 0.82 | 0.69 |
| 72-h window (primary test) | 0.76 (0.68–0.82) | 0.77 | **0.74** |
| Release day alone / day before / two days before | 0.83 / 0.68 / 0.56 | | |

- **The last 24 h carry the signal.** In a logistic model with both, the 24-h stress is strong (p = 0.012; p < 0.001 with known-date events only) and the 72-h stress adds nothing (coefficient ≈ 0, p = 0.5); equivalently, given the release day's load, the preceding 48 h add nothing (p = 0.38). AIC improves by 22 over the 72-h model.
- Every one of the 32 natural days had loading on that path on the release day. On natural days the release-day stress (median 36 Pa) was about as large as the preceding 48 h (35 Pa); on loaded days without a natural it was half as large (19 vs 39 Pa).
- **Path picking still prefers 72 h** (within-day 0.74 vs 0.71): which path releases depends on where wind has deposited over several days; when it releases depends on the last day.
- **Rate at a fixed total is suggestive, not established.** At equal 72-h stress, the odds of a natural are ≈ 3× higher when all of the 3-day load came in one day than when it was evenly spread (logistic, 95 % CI includes 1, p = 0.20; for snowfall concentration alone p = 0.05). Only 432 loaded zone-days had ≥ 80 % of their load in one day, with 3 naturals (9 per 1,000 at 30–60 Pa vs 2–2.4 for spread or mixed loading).

Caveats: the release day's load includes any hours after the release; daily resolution cannot separate *fast* from *recent* loading; and naturals are logged when observers are out, which is often during or just after storms (§3.1; tested in §3.6). Hour-by-hour stress for the 26 naturals that have a release time is in §3.4.

This supports the reading that recent loading drives natural release and older load does not count — consistent with older load having strengthened (sintering) or relaxed, and with the excess-stress / time-to-failure relation. It does not by itself establish shear-initiated nucleation; the normal-stress variant in §3.5 is the discriminating test.

### 3.4 Hotspot stress before timed releases (anecdotal)

The 21 storms with a timed natural give a built-in comparison: the 26 paths that released against the 79 paths that were loaded by the same storms over the same hours and did not release.

| Hotspot stress, from −24 h | Released paths (26) | Other paths, same storms (79) |
|---|---|---|
| Median at −24 / −12 / −6 / 0 h | 1 / 16 / 28 / 35 Pa | 0 / 12 / 22 / 30 Pa |
| Share of the 24-h stress added in the last 12 h | 47 % | 49 % |
| Still rising in the last 3 h (> 1 Pa) | 18 of 26 (69 %) | 55 of 79 (70 %) |
| Faster loading in the last 6 h than in the 6 h before | 13 of 26 (50 %) | 47 % |
| Stress added in the 6 h after the release time | +6 Pa | +5 Pa |

- **The hourly stress curve doesn't separate released from non-released paths.** Released paths sit slightly higher, but their curves have the same shape. Stress builds through the storm, is still rising at the release hour on about 70 % of paths either way, and keeps rising after it. Stress rising at release, and over half of it coming in the last 12 h, describe the storm, not the release.
- **Loading rate picks the path no better than the stress level.** Within a storm, the stress level at release ranks the released path above the others in 70 % of comparisons. The rate over the last 3 h does 59 %, over the last 6 h 62 %, and from −12 to −6 h 68 %. (The 24-h rate is the stress level divided by 24, since stress is counted from −24 h.) The released path had the highest hotspot stress of the five in 9 of 26 cases (about 5 expected by chance). Wind-loaded storms separate the paths clearly, for example 2013-12-01 (#6) and 2024-01-13 (#3). Snowfall-only storms load all paths almost equally, for example 2024-03-14 and 2025-03-04.
- **Releases don't follow the fastest loading.** The fastest hourly increase came a median of 11 h before release (range 0–22 h).
- **At the station, loading was going on before every release.** In 22 of 26, wind was above the transport threshold in at least 5 of the 6 hours before release; this is true in 40 % of winter hours. The other four had snowfall in the last 6 h (2023-12-02, and 2024-03-14 on #3 and #4, near-calm with 10 mm SWE in 6 h) or NW transport in 4 of the last 6 h (2023-12-25). Snow had last increased within 6 h of release in 15 of 26. None released after both snowfall and transport had stopped.
- **Some releases came from wind alone.** 2020-12-16 and 2022-11-28 (#6) and 2023-12-25 (#3) had no new snow at the station in the 24 h before release. These are also the events with the lowest modelled stress (5–20 Pa). Either the model underestimates wind loading there, or load from before the 24-h window mattered.
- **Cold storm releases.** Temperature at release was −4 to −19 °C. Even the afternoon spring events (2020-03-22 13:30, 2024-05-07 16:00–17:00) were near −9 °C, in snow and wind. Only 2025-03-23 (#1, 15:33, −4 °C) could have had a sun or warming component.
- **The release-day window includes load after the slide.** In 20 of 26 cases snow kept falling later the same day; in 8 the post-release share was larger than the 24 h before release (2024-03-14: 20 mm before, 20 mm after). The release-day AUC in §3.3 is therefore somewhat optimistic.
- **This window can't test excess stress vs time to release (prediction 6).** Measured from the first hour above 5 Pa, the time to release *grows* with stress at release (ρ = 0.56, p = 0.003), the opposite of T ≈ α / (τ − τ_thresh). But the window starts at −24 h, so storms that load for longer both reach higher stress and show a longer delay. The test needs loading counted from storm onset (§5).

**Reading.** The hourly analysis confirms that naturals released during storms: cold, with wind transport or snowfall still going on, and none after loading had stopped. That fits loading having to outpace weak-layer healing, but it is a property of the storms, and the same storms loaded the paths that did not release in the same way. Beyond that, the hourly stress adds nothing to the daily analysis (§3.3): it doesn't show what made one path release and not another, or why at that hour. Caveats: release times are converted as MST (UTC−7), so March–May times may be an hour off; snowfall resolves in 2.5 mm steps; and observers on the highway mostly see slides during storm operations, so releases after storms may be under-recorded (§3.6).

![Stress before timed releases, by storm](../figures/seven_sisters_event_stress_panels.png)

*Figure 2. Hotspot stress margin (2nd-highest cell; station snow plus MicroMet wind deposition, accumulated from −24 h) per storm with a timed natural, for all five paths. Bold lines with dots: released paths and release times. Faint dashed: paths that did not release. Grey: stress from snowfall alone at the steepest open cell — the gap above it is wind loading.*

### 3.5 Shear or normal stress? (the stress-variant test)

On any one cell, shear stress (g·SWE·sinθ cosθ), the shear margin (g·SWE·cos²θ·(tanθ − μ)) and normal stress (g·SWE·cos²θ) all scale with the same load, so they cannot be told apart from timing. They differ in how they weight slopes: the shear margin is zero at 30° and rises steeply with slope; normal stress is highest on the flattest cells. Which weighting picks the days, the paths and the per-path counts is the one available test of shear- vs collapse-driven release. The wind model was rerun with `--stress` set to each variant; snowfall, wind deposition, forest buffer, the 60° cap and the method for P99 thresholds (from each variant's own distribution) are unchanged (`src/stress_variant_test.py`).

| Stress per unit load | Day AUC, 72 h (P99) | Day AUC, 24 h (hotspot) | Within-day AUC, 72 h (P99) | Within-day, 72 h (hotspot) | Per-path ρ (deviance) |
|---|---|---|---|---|---|
| **Shear margin** cos²θ(tanθ − μ) | **0.76** (0.68–0.82) | 0.83 | **0.74** (0.64–0.83) | **0.74** | **0.82** (2.8) |
| Shear stress sinθ cosθ | 0.75 | 0.84 | 0.73 | 0.75 | 0.82 (2.2) |
| Normal stress cos²θ, slopes > 30° | 0.75 | 0.84 | 0.66 (0.53–0.77) | 0.67 | 0.56 (4.2) |
| Normal stress cos²θ, all slopes | 0.75 | 0.84 | 0.66 (0.53–0.77) | 0.66 | 0.56 (4.6) |

*Expected natural days per path (#1 / #2 / #3 / #4 / #6; observed 8 / 1 / 12 / 3 / 8): shear margin 6.4 / 1.8 / 9.0 / 4.0 / 10.9; normal stress > 30° 9.2 / 3.4 / 8.1 / 3.0 / 8.3.*

- **Timing doesn't discriminate.** Day AUCs agree within 0.015 at 72 h and 0.01 at 24 h. The normal-stress P99 is slightly but consistently lower at 72 h (paired bootstrap p = 0.005), slightly higher at 24 h (n.s.).
- **Path picking does.** Normal stress drops the within-day AUC by 0.08 (paired bootstrap: p = 0.06 for the zone P99, 0.02–0.04 for the hotspot), and at 24 h by 0.06 (p ≈ 0.13). Pure shear stress matches the shear margin (difference ≤ 0.01).
- **The per-path pattern does too.** Normal stress over-predicts Sister #2 (3.4–3.6 vs 1 observed) and Sister #1, and under-predicts Sister #6; ρ falls from 0.82 to 0.56 and the Poisson deviance rises from 2.8 to 4.2–4.6.
- **Head to head.** The two predictors correlate at r = 0.99 across zone-days. With both in a logistic model of the 72-h zone P99, the shear margin keeps a positive coefficient (p < 0.001) and normal stress takes a negative one (p ≤ 0.001): what carries the signal is the *difference* between them — load on steeper cells. For the hotspot cell and for the 24-h window the two can't be separated (p > 0.3).

**Reading.** The data favour shear stress as what decides **where** a natural slab releases; they say nothing about **when** beyond the load itself. Even restricting normal stress to slopes > 30° — the slopes where a slab can slide — leaves it worse, so the result is not just "slabs need steep ground". This is what shear-driven nucleation predicts. It is not proof of it: once a weak layer fails by collapse, shear stress still drives the slab to slide, so a steeper-weighted predictor would also favour avalanches whose weak-layer crack started by collapse but that only release where the slope can carry the slab. The differences are modest (bootstrap p 0.02–0.06 for path picking, on 32 natural days), and four variants and several metrics were compared.

---

### 3.6 The record as positive-unlabelled data

**The problem.** A zone-day with no recorded natural is *unlabelled*, not a confirmed day without one: a natural may have released unseen. Every model in this project therefore estimates the probability of a **recorded** natural, P(natural | load) × P(recorded | natural, conditions). If the recording probability were constant, this would cost little. The unseen naturals hidden among the "negatives" pull AUCs down, but naturals are a few per thousand zone-days, so even if half went unseen the AUCs would move by < 0.01. Rate ratios and the shape of the rate curve would be unbiased; absolute rates, such as the 0.2–0.6 % of hotspot days that release (§3.1), would be lower bounds. The real risk is that recording depends on conditions that also raise the predictor: observers are out after storms (§3.1).

**What is seen.** While the pass is open, naturals that reach US-6 are almost always found, because the debris has to be cleared. Naturals that stop mid-path are seen only when someone looks. The record agrees: in 2009–2021 (the terminus is not recorded after that), 8 of the 9 road-reaching natural zone-days have a known date, against 3 of the 5 that stopped mid- or top-path. None of the three naturals in the least loaded half of zone-days (< 30 Pa) reached the road: two stopped mid-path and one has no terminus recorded.

**Tests** (`src/pu_analysis.py`):
1. *Tipping point.* Suppose naturals in a low-detection class of zone-days are recorded with relative probability r. Then each recorded natural there stands for 1/r naturals (inverse-propensity weighting), and every result is recomputed for r from 1 down to 0.05. Two classes are used: lightly loaded zone-days (hotspot stress < 30 Pa, the least loaded half), and quiet days (72-h new snow < 5 mm SWE, when crews are not out).
2. *Subsets where unlabelled ≈ negative.* (a) Only road-reaching naturals count as positives. Zone-days with other naturals, or with no terminus, are dropped (2009–2021). (b) Observer days: a control day or the day after (2009–2021). (c) Only known-date naturals.

| Low-detection class, r | Day AUC, 72-h P99 (95 % CI) | Day AUC, 24-h hotspot (CI) | Within-day AUC | Rate ≥ 80 Pa ÷ < 30 Pa | Peirce-best cut |
|---|---|---|---|---|---|
| none (r = 1) | 0.76 (0.69–0.82) | 0.83 (0.74–0.89) | 0.75 | 20× | 30 Pa |
| below 30 Pa, r = 0.5 | 0.72 (0.64–0.81) | 0.80 (0.72–0.88) | 0.74 | 10× | 26 Pa |
| below 30 Pa, r = 0.2 | 0.65 (0.56–0.80) | 0.74 (0.67–0.87) | 0.73 | 3.9× | 26 Pa |
| below 30 Pa, r = 0.1 | 0.57 (0.49–0.81) | 0.68 (0.62–0.87) | 0.71 | 2.0× | 14 Pa |
| below 30 Pa, r = 0.05 | 0.49 (0.41–0.80) | 0.62 (0.57–0.86) | 0.70 | 1.0× | 14 Pa |
| quiet days, r = 0.2 | 0.64 (0.56–0.77) | 0.74 (0.64–0.86) | 0.79 | 5.2× | 26 Pa |
| quiet days, r = 0.1 | 0.60 (0.52–0.76) | 0.72 (0.61–0.85) | 0.80 | 3.3× | 26 Pa |
| quiet days, r = 0.05 | 0.58 (0.48–0.73) | 0.70 (0.56–0.84) | 0.81 | 2.4× | 26 Pa |

| Subset (2009–2021 unless noted) | Zone-days | Naturals | Day AUC, 72-h P99 (CI) | Day AUC, 24-h hotspot | Rate ≥ 80 ÷ < 30 Pa | Peirce-best cut | Within-day, shear margin / normal stress |
|---|---|---|---|---|---|---|---|
| All naturals | 10,795 | 15 | 0.70 (0.62–0.81) | 0.78 | 11× | 32 Pa | 0.78 / 0.70 |
| Road-reaching naturals only | 10,789 | 9 | 0.78 (0.71–0.85) | 0.92 | none below 30 Pa | 37 Pa | 0.72 / 0.64 |
| Mid- or top-path naturals only | 10,785 | 5 | 0.58 (0.48–0.76) | 0.64 | none above 80 Pa | 14 Pa | 0.85 / 0.80 |
| Observer days | 1,575 | 10 | 0.46 (0.35–0.62) | 0.68 | 1.1× | 84 Pa | 0.75 / 0.68 |
| Observer days, pre-empted paths and 2019-11-30 removed | 659 | 6 | 0.59 (0.51–0.69) | 0.81 | none below 30 Pa | 43 Pa | 0.78 / 0.33 |
| Known-date naturals only, 2009–2026 | 16,119 | 26 | 0.77 (0.70–0.84) | 0.86 | 18× | 34 Pa | 0.73 / 0.64 |

**Findings.**
- **The rising rate survives unless detection on lightly loaded days is about 10× lower.** With the lightly loaded class, the rate ratio stays ≥ 2 down to r = 0.1, and the 72-h day AUC's lower bound reaches 0.5 near r = 0.1. With the quiet-day class, a rate ratio ≥ 2.4 survives every r tested. Eight of the 11 quiet-day naturals followed wind loading with little new snow and sit in the upper half of added stress anyway. The Peirce-best cut moves around (14–30 Pa), which is expected on a flat skill curve (§3.1) and is not read as a threshold. The 24-h day AUC (lower bound ≥ 0.56) and path picking (≥ 0.70) survive every r in both classes.
- **The best-labelled naturals show the relation most strongly.** Road-reaching naturals give a day AUC of 0.78 (0.92 for the 24-h stress), the best separation (Peirce skill 0.58 vs 0.39 for all naturals) and none in the 5,396 least loaded zone-days (< 30 Pa). If the rising rate were made by naturals going unseen on quiet days, the class that is almost always found would show it weakest. One caveat: reaching the road takes a larger avalanche, and larger naturals follow higher stress (§3.2), so this comparison mixes detection with size. The five mid-path naturals show little timing skill (AUC 0.58, two with estimated dates), but they pick the path well (0.85).
- **Observer days are not a clean subset, because control pre-empts naturals.** On a control day or the day after, observers are present. But on 58 % of those zone-days, explosives had released a slab on the same path that day or the day before (64 % at ≥ 80 Pa). Those zone-days are naturals pre-empted by control, not negatives, and they are removed preferentially at high stress. One cycle also dominates the 10 naturals: on 2019-11-30, Sisters #1–#3 released naturally around 10:00 during a closure, before control at 12:45. Two of them (Sisters #1 and #2) came at 15–26 Pa, and they are two of the record's three naturals in the least loaded half of zone-days. With the pre-empted paths and that day removed, the subset gives AUC 0.59 (24-h: 0.81), but on 6 naturals, all on storm days with a narrow stress range. So on a controlled path, unlabelled zone-days mix three kinds: true negatives, unseen naturals and pre-empted naturals. Pre-emption removes high-stress positives, so in the full record it works *against* the model, the opposite of detection bias.
- **The shear vs normal test holds in every subset.** The shear margin picks the released path better than normal stress on road-reaching naturals (0.72 vs 0.64), known-date naturals (0.73 vs 0.64), mid-path naturals (0.85 vs 0.80) and observer days (0.75 vs 0.68). Path picking compares paths on the same day, so a day-level observer effect cancels. It would be biased only if paths differ in how visible they are from the road.

**Reading.** Unrecorded naturals do change what the model is: it predicts *recorded* naturals, its absolute rates are lower bounds, and calibrated probabilities would need a detection model (§5, item 4). They do not change the conclusions. The results most exposed to observer bias are the rate trend and day skill (predictions 2–3). They hold unless detection on unloaded days is roughly an order of magnitude lower than on loaded days, and the naturals that are almost always found show them more clearly. Path picking, and with it the one test that favours shear over normal stress (prediction 5), is largely immune.

---

## 4. Limitations

- **Same model, same caveats.** Loading comes from the wind model and stress model of the [companion note](terrain_analysis_report.md), with its limitations: modelled, not measured, loading; saltation only; one snow station; SNOTEL SWE in 2.5 mm steps.
- **No threshold value.** The model gives only the stress added by recent loading, not the existing slab stress (≈ 0.5–2 kPa) or the weak layer's strength. Added stress on natural days spreads widely, and the skill curve is flat from ~25 to 70 Pa. The record supports a rising release rate, not a threshold in pascals (§1, §3.1).
- **Weak-layer state is not modelled.** This is the most likely reason heavy loading rarely produces a natural (§3.1).
- **Observation timing.** Two-thirds of 2009–2021 naturals were logged on a control day or the day after; naturals are seen when observers are out, mostly during and just after storms. The record is positive-unlabelled: days without a recorded natural are not confirmed negatives, so the models predict *recorded* naturals and absolute rates are lower bounds. The main results survive unless naturals on unloaded days are recorded about 10× less often (§3.6). Many dates are estimated, and only 26 records have a release time.
- **Daily vs hourly.** The 24/48/72-h windows are calendar days and include load after the release (§3.4). Release times are converted as MST, so March–May times may be an hour off.
- **Shear vs collapse.** On a given cell shear and normal stress scale with the same load, so timing can't separate them; only the slope weighting can (§3.5). That test favours shear but can't separate shear-driven initiation from shear-driven sliding after a collapse.

---

## 5. Next steps

1. **Excess stress vs time to release**: slow shear nucleation predicts that a larger excess stress shortens the delay between the start of loading and release. The fixed 24-h window of §3.4 can't test this: it cuts off long storms, which then show both higher stress and a longer delay. Count loading from each storm's onset, end the window at the release time, and collect more releases with accurate times.
2. **Separate initiation from sliding**: the stress-variant test (§3.5) can't tell shear-driven initiation from shear-driven sliding after a collapse. Repeat it with the slope gate raised (e.g. normal stress only on slopes > 35°) and with patch-scale stress (hotspots at the critical-crack-length scale vs whole-slab driving stress), to see which scale carries the shear signal.
3. **Weak-layer information**: add a snowpack indicator (e.g. persistent weak layer present, from CAIC observations or a snowpack model such as SNOWPACK driven by CALVP/LBAC2) to the release-rate analysis — the step most likely to turn "heavily loaded" into "release likely", and the only route to a threshold measured against the weak layer's actual stress and strength.
4. **Observation timing**: two-thirds of naturals were logged on a control day or the day after, so the record is tied to when crews are out. A CDOT mission log (including missions without results, and after 2021) would let control be modelled properly — as both a slab-removal and an observation process — instead of as simple censoring (§3.1). With it, the record can be fitted as positive-unlabelled data with an explicit detection model, as in ecological occupancy models (MacKenzie et al. 2002): latent release × probability of being recorded, which depends on observer effort, road status and terminus. That would turn the model's output from "recorded natural" into a calibrated release probability (§3.6).
5. **Field observation**: bed-surface and crown geometry of naturals vs skier-triggered slabs; seismic or acoustic monitoring for slow precursors in a start zone such as Sister #1's west wall.

---

## Appendix — reproducing

Run the wind model and storm test first (see the [companion note](terrain_analysis_report.md), Appendix B), then:

```bash
python src/threshold_analysis.py --site sisters                   # release rate vs added stress, size (§3.1–3.2)
python src/loading_rate.py --site sisters                         # 24/48/72-h windows, loading rate (§3.3)
python src/event_stress_timeline.py --site sisters                # hourly stress before timed releases (§3.4)
python src/event_rate_compare.py --site sisters                   # released vs non-released paths, same storms (§3.4)
for v in normal normal30 shear; do                                # stress variants (§3.5), ~7 min each
    python src/micromet_loading.py --site sisters --stress $v --tag _st_$v
done
python src/stress_variant_test.py --site sisters                  # shear vs normal stress (§3.5)
python src/pu_analysis.py --site sisters                          # positive-unlabelled checks (§3.6)
```

## References

- Colorado Avalanche Information Center (CAIC) highway observer database, 2009–2021, and CAIC avalanche records export, 2026.
- Gaume, J., Gast, T., Teran, J., van Herwijnen, A. & Jiang, C. (2018). Dynamic anticrack propagation in snow. *Nature Communications* 9, 3047.
- Gvirtzman, S., Kammer, D. S., Adda-Bedia, M. & Fineberg, J. (2025). How frictional ruptures and earthquakes nucleate and evolve. *Nature* 637, 369–374. https://doi.org/10.1038/s41586-024-08287-y
- Heierli, J., Gumbsch, P. & Zaiser, M. (2008). Anticrack nucleation as triggering mechanism for snow slab avalanches. *Science* 321, 240–243.
- Elkan, C. & Noto, K. (2008). Learning classifiers from only positive and unlabeled data. *Proceedings of the 14th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, 213–220.
- MacKenzie, D. I., Nichols, J. D., Lachman, G. B., Droege, S., Royle, J. A. & Langtimm, C. A. (2002). Estimating site occupancy rates when detection probabilities are less than one. *Ecology* 83, 2248–2255.
- Trottet, B., Simenhois, R., Bobillier, G., Bergfeld, B., van Herwijnen, A., Jiang, C. & Gaume, J. (2022). Transition from sub-Rayleigh anticrack to supershear crack propagation in snow avalanches. *Nature Physics* 18, 1094–1098.
