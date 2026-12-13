# Natural Avalanche Start Zones

### Can the weak-layer crack behind a natural dry slab avalanche start as a slow shear rupture? A test on the Seven Sisters paths, Loveland Pass, Colorado

> *About this document: written by Ron Simenhois with the help of Claude (Anthropic's AI assistant). Claude was also used to write much of the analysis code and to draft the research notes. The hypothesis, field knowledge and interpretation are the author's, and results were reviewed by the author.*

This is a **research project**, not an operational forecasting tool. This page is the overview. The detail is in two research notes and a code guide (see [Documents](#documents)).

## In brief

- **The question.** Skier-triggered slab avalanches are usually thought to start by weak-layer collapse (an *anticrack*). Could the weak-layer crack under a *natural* dry slab avalanche instead start as a slow shear failure at a local stress hotspot, the way laboratory frictional ruptures and earthquakes start (Gvirtzman et al. 2025)?
- **The test.** On the five active Seven Sisters paths above US-6, a wind-loading and stress model was run for every day from 2009 to 2026. Its output was compared with 36 recorded natural slab avalanches.
- **What fits.** Naturals come from wind-loaded hotspots, not from the steepest zones. The quiet path, Sister #2, gets no W–NW wind deposition. Releases are rare at low added load and about 20× more frequent at the highest. The last 24 h of loading carry the timing signal. All timed releases came during cold storms while loading was still going on. Shear stress picks which path releases better than normal stress (the weight of the snow pressing down) does.
- **What it doesn't show.** Most of these patterns would also follow from collapse-driven release. Only the shear vs normal stress test favours shear, and only modestly. The model sees only the stress *added* by recent loading, not the existing stress on the weak layer or its strength, so it can't give a threshold value. Hour-by-hour modelled stress doesn't separate the path that released from the others in the same storm. The excess-stress vs time-to-release law, the paper's central relation, is not tested yet.
- **Bottom line.** Shear nucleation is a **feasible** explanation for how natural dry slab avalanches start in this record. The record doesn't show it is the only one.

---

## The question

Skier-triggered slab avalanches are usually thought to start as an *anticrack*: a fast, local overload collapses the weak layer, and the collapse spreads. Natural slab avalanches are different. Nobody is on the slope, and the load builds over longer periods with snowfall and wind transport.

This project asks whether the crack in the weak layer under a natural dry slab avalanche can start in another way: **as a slow shear failure that nucleates at a local stress hotspot**, the way laboratory frictional ruptures and earthquakes do. The aim is to test whether this is a feasible explanation, not to rule out the anticrack picture. The idea comes from Gvirtzman, Kammer, Adda-Bedia & Fineberg (2025), [*How frictional ruptures and earthquakes nucleate and evolve*](https://doi.org/10.1038/s41586-024-08287-y) (*Nature* 637, 369–374). That paper is about friction experiments, not snow. Applying it to snow is this project's hypothesis.

The work is about **how a natural slab avalanche starts: how the crack in the weak layer begins (nucleation)**, not how the crack propagates once it is running.

---

## The idea borrowed from earthquake physics

In the laboratory experiments, a rupture does not start from the average stress on the interface. It starts where the **local** shear stress passes a threshold. There, a small patch begins to slip and grows slowly. Once the patch is large enough, it becomes a fast, running rupture. The more the local stress exceeds the threshold, the sooner that happens: the time to rupture is roughly T ≈ α / (τ − τ_thresh).

Carried over to snow, it looks like this:

![Proposed shear-nucleation sequence](docs/img/nucleation_schematic.svg)

*Proposed start of a natural dry slab avalanche, in cross-section. Wind deposits snow on the steepest part of the slope, pushing the shear stress on a small patch of the weak layer above its threshold (1). The crack grows slowly while it is small and confined (2). Once it reaches the critical crack length, ordinary fracture mechanics take over, the crack runs and the slab releases (3).*

Snow adds an ingredient that the friction experiments do not have: **sintering**. A weak layer heals while the crack grows, so the crack must grow faster than the layer heals. Two things may help it win:

- **Continued loading** keeps raising the excess stress τ − τ_thresh, which speeds up growth. This fits the field rule that 30 cm of snow in one day is far worse than 10 cm a day for three days.
- **Slip between the two faces of the crack.** Inside the slipping patch, the snow above the weak layer moves relative to the snow below it. That motion may stop or slow the bonds from re-forming across the crack, and as the patch edge advances it keeps meeting fresh, unsintered contacts.

---

## What the hypothesis predicts

Suppose the weak-layer crack under a natural slab avalanche starts as described above: shear stress passes a local threshold at a hotspot, the crack grows slowly while loading outpaces healing, and it runs once it reaches critical length, sooner when the excess stress is larger. Then the record should show:

1. **Releases come from local hotspots.** Paths should differ by where load concentrates, not by their average steepness.
2. **Releases are rare at low load and become more frequent as the load grows.** The model gives only the stress *added* by recent loading. It doesn't know the stress already on the weak layer or the layer's strength, so it can't measure the threshold itself. What it can test is the shape: few releases at small added load, and a rate that keeps rising with it.
3. **Recent loading matters more than old loading**, because old load has had time to sinter.
4. **Releases happen while loading is still going on**, not after it stops.
5. **Shear stress, not the weight of the snow pressing down (normal stress), decides where a natural avalanche releases.** This is the only prediction that separates shear initiation from collapse initiation. The other four would hold for any threshold-type failure.
6. **A larger excess stress shortens the time to release.** This is the most direct test of the paper's law. It is not tested yet (see [next steps](#what-would-test-it-further)).

---

## The test case: Seven Sisters

The Seven Sisters are avalanche paths above US-6 on the east side of Loveland Pass. The Colorado Department of Transportation (CDOT) controls them with explosives, and every mission shoots all the paths. Five start zones are active. They face the same storms and are shot together, so their natural-avalanche counts can be compared directly. Yet those counts differ a lot:

| Path | Sister #1 | Sister #2 | Sister #3 | Sister #4 | Sister #6 |
|---|---|---|---|---|---|
| Natural slab avalanches, 2009–2026 | 10 | **1** | 12 | 4 | 9 |

All five start zones are about equally steep. On slopes between roughly 37° and 45°, the shear stress produced by a given load is nearly the same, so steepness alone can't explain the differences. What can differ is **where the wind puts the snow**, and that makes these paths a good natural experiment for the hotspot idea.

![Seven Sisters start zones](figures/seven_sisters_sz_slope_map.png)

*The five start zones, coloured by slope, on aerial imagery. North is up; the slopes face north.*

### How the test works

1. **Terrain:** a 1 m lidar elevation model of the start zones, with forest mapped from a drone survey.
2. **Wind loading:** a terrain-wind and snow-transport model, driven by the ridge-top weather station, run for every hour from 2009 to 2026. It shows where wind erodes snow and where it deposits it.
3. **Stress:** for every 1.2 m cell and every day, new snowfall plus wind deposition is turned into the added shear stress on a weak layer.
4. **Comparison with the record:** 36 natural slab avalanches from the Colorado Avalanche Information Center (CAIC), 26 of them with a recorded release time.

The main test (72-h load, stress at the most stressed cells) was chosen before the results were seen. Some later changes were made after seeing results, such as redrawing one start zone; the notes say which and why.

---

## Results, prediction by prediction

| # | Prediction | What the Seven Sisters record shows | Verdict |
|---|---|---|---|
| 1 | Releases come from local hotspots | Steepness does not track natural counts. Wind landing sites and stress hotspots do. **Sister #2, the quiet path, has no landing sites for W–NW winds and no hotspots.** Expected natural days per path (6.4 / 1.8 / 9.0 / 4.0 / 10.9) match those observed (8 / 1 / 12 / 3 / 8). | Consistent |
| 2 | Rare at low load, rising with it | Releases are about **20× more frequent** on the most heavily loaded zone-days (top 11 %) than on the least loaded half, and the odds rise by about 20 % per 10 Pa of added stress. Only 3 of 32 natural days came from the least loaded half. The record gives **no usable threshold value**: added stress on natural days spreads widely (68 ± 34 Pa) and overlaps with other days (37 ± 33 Pa). The best cut-off is anywhere between about 25 and 70 Pa, and even if it were sharper, it would be an increment on top of an unknown existing stress and strength. Naturals that reached the road, which are almost always found, show the rising rate most clearly. | Consistent (the shape, not a threshold value) |
| 3 | Recent loading matters most | The **last 24 h** of loading predicts natural days better than the 72-h load. Once the last 24 h are known, the earlier 48 h add nothing. | Consistent |
| 4 | Release during loading | All 26 timed releases came while wind transport or snowfall was still loading the path, mostly within hours, and none after loading had stopped. All were cold (−4 to −19 °C), not warming events. The hour-by-hour modelled stress adds little: paths in the same storms that did not release built up stress the same way. | Consistent (anecdotal; describes the storms more than the release) |
| 5 | Shear, not normal stress, decides where | Both stress measures predict *when* equally well. **Shear stress picks *which path* releases better** (74 % vs 66 % of comparisons), and it fits the per-path counts better. | Favours shear over normal load |

**How well the model works overall.** Scoring every winter day, the 72-h stress model ranks a day with a natural slab avalanche above a day without one **76 % of the time**. On days with a natural, it ranks the path that released above the others 74 % of the time. Snowfall alone does nearly as well at the timing but cannot pick the path; the wind loading does that. Events from 2021–2026 score as well as those from 2009–2021. Because a day with no recorded natural may still have had an unseen one, these scores are for *recorded* naturals; the results hold unless naturals on quiet, unloaded days are recorded about 10 times less often than after storms (see caveats).

![Nucleation potential and observed vs expected natural days](figures/seven_sisters_nucleation_potential.png)

*Left: where the model expects weak-layer cracks to nucleate (summed stress above threshold per season), with natural release points. Right: observed vs expected natural days per path.*

---

## What this does and does not show

The question is whether shear-mode nucleation is a **feasible** explanation for how natural dry slab avalanches start. The project does not try to disprove the mixed-mode anticrack picture. The two may even work together: a crack could nucleate slowly in shear and then propagate with weak-layer collapse.

**What it shows.** In this record, natural dry slab avalanches behave the way local-threshold shear nucleation predicts. They start in wind-loaded hotspots. They are rare at low added load and become more likely as the load grows. They release during loading, driven by the last day's load. And shear stress picks the path better than normal stress does. Nothing in the record contradicts the shear picture, so it passes this first feasibility test.

**What it does not show.** Predictions 1–4 would also hold for other threshold-type failures, including collapse, because on a given cell shear and normal stress rise with the same load. Prediction 5 is the one that favours shear, and only modestly. Even when a crack starts some other way, shear stress is what makes the slab slide, so a shear-weighted model would also be better at picking where avalanches *release*. The data therefore **support shear nucleation as feasible, without singling it out as the only mechanism.**

**Main caveats:**
- Only five paths, so no path-level correlation reaches conventional significance.
- 36 natural avalanches, many with estimated dates.
- Loading is modelled, not measured. The wind model covers snow bouncing along the surface (saltation) only, not snow carried higher in the air (suspension).
- One snow station represents the whole site.
- The model gives only the stress *added* by recent loading. The existing slab already puts roughly 0.5–2 kPa of shear on the weak layer, and neither that nor the layer's strength is known. So the added stress can rank days and paths, but the record can't fix a threshold in pascals. Weak-layer conditions are not in the model. Heavy loading is close to necessary but far from sufficient: on a typical path, half of all winter days carry as much added stress as most natural days do, and only 0.2–0.6 % of those days produce a recorded natural (a lower bound, since some naturals go unseen).
- Naturals are mostly seen when control crews are out. The record is therefore tied to observer presence, and control can't be treated as simple removal of events.
- A day with no recorded natural isn't proof that none happened. In machine-learning terms the record is *positive-unlabelled*, so the model predicts *recorded* naturals. Testing for this shows that the rising rate and timing results would disappear only if naturals on quiet, unloaded days were recorded about 10 times less often than after storms. Naturals that reached the road, which are almost always found, show the pattern more clearly. Path picking, and with it the shear vs normal test, compares paths on the same day, so it is largely unaffected ([release note §3.6](docs/release_mechanism_note.md)).

---

## What would test it further

- **Excess stress vs time to release** (prediction 6, untested so far): the paper's central relation. It needs more natural releases with accurate times, and stress computed up to the release hour.
- **Separating initiation from sliding:** repeat the shear vs normal test on steeper terrain only, and at patch scale vs whole-slab scale.
- **Field evidence:** compare the crown and bed-surface geometry of natural avalanches with skier-triggered ones. Seismic or acoustic monitoring could detect slow precursors in a start zone.
- **Measured loading:** a snow-on drone survey after W–NW and SW storms.
- **Weak-layer information:** a snowpack indicator from observations or a snowpack model, to explain why most hotspot days do not release.
- **CAIC avalanche occurrence records:** fuller records, including control missions after 2021, to model when observers are out. With them, the record could be fitted with an explicit detection model, turning "probability of a recorded natural" into a calibrated release probability.

---

## Documents

| Document | Read it for |
|---|---|
| **This page** | The question, the hypothesis and the results in brief |
| [docs/terrain_analysis_report.md](docs/terrain_analysis_report.md) | **Which paths release and why:** site, data, the wind-loading and stress model, landing sites, hotspots, expected vs observed counts, the storm-by-storm test, loading days by wind direction |
| [docs/release_mechanism_note.md](docs/release_mechanism_note.md) | **When natural avalanches release and how the weak-layer crack might start:** the shear-vs-anticrack foreword, release rate vs added stress, avalanche size, loading rate, hour-by-hour stress before timed releases, the shear vs normal stress test, and the check for unrecorded naturals (positive-unlabelled record) |
| [docs/code_guide.md](docs/code_guide.md) | Data sources, environment setup, run order, scripts and outputs |

| Topic on this page | Where the detail is |
|---|---|
| Hotspots, landing sites, Sister #2 | Terrain report §5.4–5.6 |
| Storm-by-storm skill | Terrain report §5.7 |
| Release rate vs added stress | Release note §3.1 |
| Last 24 h of loading | Release note §3.3 |
| Releases during loading | Release note §3.4 |
| Shear vs normal stress | Release note foreword and §3.5 |
| Unrecorded naturals (positive-unlabelled record) | Release note §3.6; terrain report §6 |
| Limitations and next steps | Terrain report §6–7, release note §4–5 |

---

## Key references

- Gvirtzman, S., Kammer, D. S., Adda-Bedia, M. & Fineberg, J. (2025). How frictional ruptures and earthquakes nucleate and evolve. *Nature* 637, 369–374. https://doi.org/10.1038/s41586-024-08287-y
- Heierli, J., Gumbsch, P. & Zaiser, M. (2008). Anticrack nucleation as triggering mechanism for snow slab avalanches. *Science* 321, 240–243.
- Liston, G. E. & Elder, K. (2006). A meteorological distribution system for high-resolution terrestrial modeling (MicroMet). *Journal of Hydrometeorology* 7, 217–234.
- Pomeroy, J. W. & Gray, D. M. (1990). Saltation of snow. *Water Resources Research* 26, 1583–1594.
- Colorado Avalanche Information Center (CAIC) highway observer database and avalanche records.

The full reference lists are in the research notes and the [code guide](docs/code_guide.md#key-references).
