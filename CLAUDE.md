# CLAUDE.md

## Project purpose

This is a **scientific research project**, not an operational forecasting tool (for now).

It explores whether the frictional-rupture nucleation picture in Gvirtzman, Kammer, Adda-Bedia & Fineberg (2025), *How frictional ruptures and earthquakes nucleate and evolve* (Nature 637, 369–374; PDF in `sources/`), applies to snow. The hypothesis is that **shear-mode nucleation is the main initiation mechanism for natural dry slab avalanches**. A slow shear failure would start at local stress hotspots above a threshold, with a rate that grows with the excess stress. Skier-triggered slabs, by contrast, are usually described as starting by anticrack collapse.

The Seven Sisters paths (US-6, Loveland Pass) are the test case. The wind-loading and stress model, the path comparison and the timing analyses all serve as tests of that hypothesis.

How to apply this:
- Frame write-ups and analyses around feasibility of the shear-nucleation hypothesis, not around operational recommendations.
- The work concerns **nucleation (initiation)**, not crack propagation. Don't cite shear-band propagation models (McClung, Bader & Salm) as the nucleation picture.
- Write-ups: `docs/terrain_analysis_report.md` (which paths release and why) and `docs/release_mechanism_note.md` (when natural avalanches release and how the weak-layer crack might start, including the shear vs normal stress test). Say "the weak-layer crack" or "a natural slab avalanche" for what nucleates, not "a slab starts".

## AI-assistance disclosure

Every document in this repo (README, research notes, code guide, and any new write-up) carries a short "About this document" note near the top. It says the document was written with the help of Claude (Anthropic's AI assistant), that Claude also helped write the analysis code, and that the hypothesis, field knowledge and interpretation are the author's. Keep that note in place and add it to new documents.

## Docs layout

- `README.md`: plain-language overview and entry point (hypothesis → predictions → results → what is and isn't shown).
- `docs/code_guide.md`: setup, run order, scripts and outputs.
- Keep the README's results table in sync when results in the notes change.
