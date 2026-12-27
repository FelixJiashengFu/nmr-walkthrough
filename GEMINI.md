# nmr-walkthrough

When the user asks to explain or solve an NMR spectrum or structure problem, use the `nmr-step-walkthrough` skill and the MCP tools: `nmr_walkthrough_guide`, `parse_nmr_peak_list`, `import_nmr_file`, `fetch_nmr_reference`, `layout_molecule`, `analyze_nmr_signals`, `verify_nmr_structure`, `validate_nmr_walkthrough`, `build_nmr_walkthrough` and `export_nmr_publication`.

Ground rule: every shift, J value and cross peak must come from the user's own spectra or peak list, or from a cited measured source. Never fill in numbers from memory. If no real data is available, ask the user for it. The builder rejects a spec without `sources`.
