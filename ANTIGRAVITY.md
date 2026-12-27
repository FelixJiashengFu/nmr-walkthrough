---
trigger: model_decision
description: Use when the user asks to explain or solve an NMR spectrum or structure problem. Builds a click-to-advance bilingual web walkthrough from real, sourced data.
---

# nmr-walkthrough

When the user asks to explain or solve an NMR spectrum or structure problem, use the `nmr-step-walkthrough` skill and the `nmr_walkthrough_guide`, `parse_nmr_peak_list`, `import_nmr_file`, `fetch_nmr_reference`, `layout_molecule`, `analyze_nmr_signals`, `verify_nmr_structure`, `validate_nmr_walkthrough`, `build_nmr_walkthrough` and `export_nmr_publication` MCP tools.

Three-stage workflow (AILSA-inspired anti-contamination pipeline):
1. **Lock measured data**: Call `nmr_walkthrough_guide` once, then acquire real data via `parse_nmr_peak_list`, `import_nmr_file` (NMR-STAR/NMReDATA/JCAMP-DX/Bruker 1r+fid+XML/Varian/JEOL .jdf/NMRium/Mnova CSV), or `fetch_nmr_reference` (BMRB/nmrXiv/NMRShiftDB2/NP-MRD/PubChem). Freeze `sources` and `spectra` verbatim.
2. **Verify chemistry & geometry**: Use `layout_molecule` for clean 2D coordinates and stereobonds, `analyze_nmr_signals` / `verify_nmr_structure` for Hoye/Fulmer/Karplus/HRMS/CASE/FID/GSD/DNMR/HOSE-Δδ/DP4+/fuzzy-HMBC/stereo checks (all explicitly tagged `predicted`/`derived`/`simulated`), and `validate_nmr_walkthrough` (`strict: true`) to clear all errors, warnings and graph-theoretic checks.
3. **Author, build & export**: Write bilingual 4-beat steps (`Observe / Rule / So / Check`), interactive `ask` or `challenge` steps, run `build_nmr_walkthrough`, and optionally export publication experimental text, `.nmrium` or blind quiz packs via `export_nmr_publication`.

Ground rule: every shift, J value and cross peak must come from the user's own spectra or peak list, or from a cited measured source. Never fill in numbers from memory. If no real data is available, ask the user for it. The builder rejects a spec without `sources`.
