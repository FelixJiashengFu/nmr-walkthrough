---
name: nmr-step-walkthrough
description: Use for any NMR explanation or structure-solving answer. Builds a click-to-advance, bilingual (中文/EN) step-by-step web walkthrough with highlighted spectra, a growing structure, read-aloud and a transcript, using only real, sourced NMR data.
---

# NMR step walkthrough / NMR 分步讲解

Explain NMR problems as a click-to-advance web page ("点一下动一下"), not as a wall of text. Each click zooms and highlights one signal, grows the structure by one piece and shows a short bilingual explanation. The method is modelled on how nmr.tips writes its solutions. Learn the method only: never copy that site's problems, wording or figures.

## 0. Ground rule: the data must be real / 底线：数据必须真实

This rule outranks everything below.

- Every shift, J value and cross peak must come from the user's own spectra or peak list, or from a cited measured source that you actually read in this session. A plausible number recalled from memory is not data. 凭记忆写出来的"差不多的数"不算数据。
- Before writing steps, find the source and check item by item. Prefer two independent sources. List them in the spec's `sources`, each with `covers` that **quotes the numbers** it gives: shifts, J values, which 2D experiments, field strength. Use Hz for J and MHz for frequency. If the source supplies pairs, enter them separately in `correlations` under the experiment type. Check `experiment` and `attributed` rows manually.
- A value you computed from the source (J from two line positions, a shift read off a figure) is real but derived: write the arithmetic into `covers`, e.g. "J = (2.276 − 2.225) / 2 × 500 = 12.75 Hz", and give its uncertainty.
- Use the source's field strength for `mhz`: multiplets are drawn at it.
- A value the source lacks but the picture needs (often J in Hz, or a 2D peak that "should be there") is flagged `est`, `Jest` or `expected`. The page then shows ≈ or *, and that step's Check says so.
- Never draw a spectrum type the source does not contain (for example a NOESY). Say what a follow-up experiment could test.
- Sources can be wrong. State a mismatch openly instead of silently replacing it with the number you believe.
- If no real data can be found, stop and ask the user for their spectra or peak list. Do not build with invented data. The builder rejects a spec without `sources`.
- Line shapes are drawn by the program from the peak list. Shifts are real, shapes are schematic: the page says so.

## 1. The process, start to finish

**A. Get the data.** Pick the row that matches what the user gave:

| The user gave | Do this |
|---|---|
| A peak list as text | Call `parse_nmr_peak_list` (CLI: `node builder/server.mjs --parse peaks.txt`). Copy its `sources` and `spectra` into the spec unchanged: the source's `covers` is the user's text verbatim, and check `solventHints` for residual solvents/impurities. Anything in `unparsed` was not read: enter it by hand and quote it. |
| An NMR file (`.str`, `.sdf`/`.nmredata`, `.jdx`, `.nmrium`, `.jdf`, Bruker `1r`/`fid`/`acqus`/`procs`/`.xml`, Varian `fid`/`procpar`, Mnova `.csv`) | Call `import_nmr_file` (CLI: `node builder/server.mjs --import file`) to extract verified shifts, traces, FIDs, 2D pairs, SHA-256 digest and (for NMReDATA / NMRium) 2D coordinates directly without retyping. |
| Spectra as images or PDF | Read the values off them (or attach a calibrated `overlayImage` for visual verification). Make one source per file, with the file name as `label` and every value you read quoted in `covers`. A value you cannot read with confidence is `est`, or left out. |
| Only a compound name, BMRB/NP-MRD ID, or PubChem CID | Call `fetch_nmr_reference` (`bmrb`, `nmrxiv`, `nmrshiftdb2`, `np-mrd`, or `pubchem`; CLI: `node builder/server.mjs --fetch bmrb <id-or-name>`) or read another measured, citable source in this session. Quote its numbers in `covers`. If nothing measured can be found, stop and ask the user for spectra. |

**B. Layout, verify & write the spec**:
- Generate clean 2D coordinates, stereobonds and collision-free `numAt` offsets with `layout_molecule` (`node builder/server.mjs --layout "<SMILES>"`) instead of hand-calculating coordinates.
- Use `analyze_nmr_signals` and `verify_nmr_structure` (`node builder/server.mjs --verify spec.json`) for computational helpers that never replace measured data: Hoye J-deconvolution (`hoye`), Gottlieb/Fulmer solvent check (`solvent`), Karplus (`karplus`), white-box increments (`increment`), HRMS exact mass (`hrms`), CASE/LSD (`case_progression`), FID FFT/ACME/ALS (`process_fid`/`synthesize_fid`), GSD deconvolution (`gsd_deconvolve`), McConnell-Bloch DNMR (`dnmr_exchange`), empirical HOSE shift prediction & Δδ heatmap (`predict_shifts`), DP4+ candidate isomer scoring (`dp4_plus`), fuzzy 4J/HMBC diagnostics (`fuzzy_hmbc`), NOE/Karplus stereochemistry (`stereo_verify`), DOSY clustering (`dosy_analyze`), and multi-nucleus coupling lookup (`multinucleus_info`).
- Write 1D/2D spectra (supporting multi-nucleus `19F`/`31P`/`15N`/`11B`/`29Si`, modern 2D `HSQC-ME`/`DQF-COSY`/`ROESY`/`H2BC`/`INADEQUATE`/`1,1-ADEQUATE`/`DOSY`, optional `ir`/`ms`, `peaks[].atoms`, `peaks[].couplings`, `peaks[].J_labels`, `candidates[]` with `provenance: { predicted: true }`, `noe_restraints[]`, `exchange` with `simulated: true`, `challenge` quizzes, `karplus` widgets, and `spinSystem`) and bilingual steps following sections 2 to 4.
- When the user needs journal experimental text (`ACS`/`RSC`/`Angewandte`/`Markdown`/`LaTeX`/`HTML`), an NMRium `.nmrium` v4 file, or a spoiler-stripped blind Student Quiz Pack (`quiz`), call `export_nmr_publication` (`node builder/server.mjs --export <format> spec.json outFile`).

**C. Check it.** Validation has four layers; fix errors, and treat every warning as a real problem:

1. Structure: ids, ranges, references between steps, peaks and atoms.
2. Provenance: every value shown as measured must appear in a source's `covers` (section 0).
3. Chemistry: the drawn structure must match the formula, every atom's valence must fit its bonds, integrals must not exceed the formula's H, and every 2D cross peak must sit on 1D peaks.
4. Teaching: one conclusion per step, every peak assigned, one final step.

**D. Build.**

1. If the MCP tools `nmr_walkthrough_guide`, `validate_nmr_walkthrough`, `verify_nmr_structure`, `build_nmr_walkthrough`, and `export_nmr_publication` are available, call the guide once, write the JSON spec, validate, then build. The validate result carries a provenance ledger: every untraced value must be quoted in `covers`, attributed with `src`, or marked `est` / `Jest` / `expected` before you build.
2. Otherwise use the builder bundled in this skill folder. Read `builder/SCHEMA.md` and `builder/examples/vanillin.json`, write a spec, and run `node builder/server.mjs --build spec.json out.html --standalone` (needs Node.js 18+, no other dependencies). The method is in `builder/STYLE-GUIDE.md`.
3. Otherwise hand-write one self-contained HTML page that meets the screen rules in section 5 and ends with a list of data sources.

**E. Hand it over.** Publish the page as an artifact where that exists, otherwise give the file path. The build result has a `handover` sentence (CLI: printed after building): include it, or say the same thing in your words. It states where the data came from and how many values are ≈ or *. Never describe an estimated value as measured.

**Before you hand it over:**

- [ ] Every source has `covers` that quotes its numbers; derived values show their arithmetic.
- [ ] `validate` reports no errors, and `--audit --strict` passes when run as `node builder/server.mjs --audit spec.json --strict`. Inspect any experiment-only and manually attributed rows.
- [ ] No chemistry warning is left unexplained.
- [ ] The prose never states a ≈ value as measured, and never mentions an experiment the sources lack as if it had been run.
- [ ] The final step names the compound, and says plainly what the data cannot decide.

## 2. One click = one reasoning move

Every step has four beats, in both Chinese and English:

- **观察 Observe** (`text`): only what is visible. δ, integral, multiplicity, J, which cross peak.
- **依据 Rule** (`rule`): the rule used, with reference values, e.g. ³J(E) ≈ 15 Hz, ³J(Z) ≈ 10 Hz. For HMBC write the bond path out: H–C(1')–O–C(1), three bonds.
- **结论 So** (`so`): exactly one inference: a fragment, a bond or an assignment.
- **核对 Check** (`check`): hedge or cross-check. Write "points to E", not "proves E". Say when a shift is not yet reliable.

2 to 4 sentences per step, 8 to 16 steps per problem. On key steps set `ask` so the reader predicts before the answer is revealed.

## 3. Order of reasoning

1. Formula and DBE, with the calculation on the board.
2. ¹H inventory: number of signal groups, integral ratio written 1 : 1 : 2 : 3 : 3, and whether it sums to the formula.
3. Set aside solvent, water and impurity signals, with the reason (non-integer integral, cannot fit the formula).
4. Pick the entry signal and say why: integral, multiplicity and shift all unambiguous, or a multiplet with only one possible position.
5. Build fragments from couplings, one fragment per step. Similar measured J values suggest possible coupling. Check multiplicity, integral and COSY.
6. ¹³C and DEPT: count carbons, check symmetry, read functional groups from shifts.
7. HSQC: pair each H with its C. Use letters a, b, c before positions are known and number only afterwards. Check sensitivity, overlap and DEPT before treating a missing cross peak as evidence for a nonprotonated carbon.
8. COSY: walk diagonal → cross peak → diagonal, one cross peak at a time, and write the chain (H-4 → H-3 → H-2). Consider weak or unresolved couplings before ending a chain.
9. HMBC: one key correlation per step to join fragments across quaternary carbons and heteroatoms. Keep the rest for a final cross-check.
10. Use measured J values or NOE for stereochemistry. Drawing estimates and predicted correlations cannot establish a configuration. Identify any geometry supplied by the sample label.
11. If ambiguous, list candidate structures and eliminate them with evidence (increment estimates, a signal that should appear but does not). Say that increments give only guide values.
12. Final check: atom count, DBE, every peak assigned, compound name. Where the data cannot decide, say so and name the experiment that would.

## 4. Fine points

- Predicted absences are evidence, but only where the expected peak should be strong.
- Name the traps: diastereotopic CH₂, pseudo-quintets and pseudo-sextets, roof effect and higher-order patterns, extra splitting from ¹⁹F or ³¹P, accidental overlap.
- Zoom into crowded regions.
- Numbers: ¹H δ to two decimals, ¹³C to one, J in Hz to one decimal, decimal points throughout. Preserve extra reported precision for close signals. Mark uncertain readings with "?".
- Keep a running table: δ, multiplicity and J, integral, assignment, rows in descending δ, assignments filled in as steps proceed.
- Cross-peak names: H3/H4 for COSY, H3/C1 for HSQC and HMBC.
- Tone: a teaching assistant at the board. Direct, conversational, a little humour, explicit warnings.

## 5. Screen rules

- The highlighted region of the spectrum and the change on the structure appear together.
- The structure grows: atoms and bonds are not drawn until deduced, and new parts use the accent colour.
- Fixed colours: COSY blue, HSQC green, HMBC orange, NOE purple.
- Every step has Chinese and English. The page offers 中文 / EN / 双语, a read-aloud button (one language at a time, system voice) and a full transcript of all steps.
- The whole lesson fits one screen on a tablet in landscape: spectrum left, structure and step card right, table and transcript as tabs.
- The table and transcript end with the data sources and an explanation of the ≈ and * marks.
- Next and Back buttons, arrow keys, click on the spectrum to advance, and a progress bar that jumps to any step.
