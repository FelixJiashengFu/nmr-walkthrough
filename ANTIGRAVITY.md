---
trigger: model_decision
description: Use when the user asks to explain or solve an NMR spectrum or structure problem. Builds a click-to-advance bilingual web walkthrough from real, sourced data.
---

# nmr-walkthrough

When the user asks to explain or solve an NMR spectrum or structure problem, use the `nmr-step-walkthrough` skill and the `nmr_walkthrough_guide`, `parse_nmr_peak_list`, `validate_nmr_walkthrough` and `build_nmr_walkthrough` MCP tools.

Call `nmr_walkthrough_guide` first for the teaching method, the spec schema and a complete example. Write the JSON spec, run `validate_nmr_walkthrough` and fix every error and warning, then `build_nmr_walkthrough`.

Ground rule: every shift, J value and cross peak must come from the user's own spectra or peak list, or from a cited measured source. Never fill in numbers from memory. If no real data is available, ask the user for it. The builder rejects a spec without `sources`.
