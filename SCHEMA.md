# Walkthrough JSON / 分步讲解格式

A lesson combines **evidence** (`sources`), **spectra**, an optional **molecule** and ordered **steps**. Start from [vanillin.json](examples/vanillin.json) or inspect the [NMR-STAR example](examples/pulegone.json) for directly reported 2D coordinates.

Pass one JSON object. Text fields accept a plain string or `{ "zh": "...", "en": "..." }` (use both). In text, `_{3}` is a subscript, `^{13}` a superscript and `**x**` bold.

```
{
  title, shortTitle?, formula?, prompt?, note?, answer?,      // answer is shown only on the step marked final
  sources: [{ id?, label, url?, covers, correlations? }],                     // where the numbers were measured. covers is REQUIRED and should QUOTE the numbers the source gives
                                                               // (shifts, J, which 2D experiments, field strength): use Hz for J and MHz for frequency.
                                                               // A value you computed from the source (J from line positions) goes in covers with its arithmetic.
                                                               // For the user's own spectra use the file or handout name as label (url optional). Sources are numbered 1, 2 ... on the page
  lang?: "both" | "zh" | "en",                                 // starting language, default both
  molecule?: {
    atoms: [{ id, x, y, label?, el?, num?, numBelow?, numAt?: [dx, dy] }],  // x,y in any unit, y grows downward; label like "CH3"; label "" draws a bare vertex (ring carbons); numAt places the number, in px
    bonds: [{ a, b, order?: 1|2|3, id? }]                      // a bond WITH an id stays hidden until a step reveals it
  },
  spectra: [
    { id, kind: "1d", src?, nucleus: "1H" | "13C" | ..., mhz?, range: [hi, lo], name?,   // mhz must be the measured field strength: multiplets are drawn at it
      peaks: [{ id, ppm, span?: [hi, lo],   // span: the source reports a range ("7.46–6.83, m"); ppm may then be omitted, the page shows the range
                mult?: "s|d|t|q|quint|sext|sept|m|br" or combos like "dq", J?: [Hz,...], nH?, type?: "CH3", intensity?, lw?, note?,   // note: the source's own annotation, kept as text
                est?: true,     // this shift is a typical literature value, not read from the cited spectrum: shown as "≈"
                Jest?: true,    // same for J: shown as "J ≈"
                src?: id | [ids] }]  // limit the search to these sources. See attribution rules below.
    },
    { id, kind: "2d", type: "COSY" | "HSQC" | "HMBC" | "TOCSY" | "NOESY", src?,   // some source must name this experiment (HSQC also matches HMQC, gHSQC, HSQC-ME)
      x: { nucleus, range: [hi, lo], ref?: <1D spectrum id drawn as projection> }, y: { ... },
      peaks: [{ id, x, y, src?, label?, weak?, expected?: true }] }   // expected: predicted from the structure, not listed by the source: grey dashed ring, label gets "*"
                       // COSY/TOCSY/NOESY: give one side, the mirror and diagonal are drawn for you
  ],
  steps: [{
    title,                      // what this click is about
    ask?,                       // question shown first; the next click reveals the rest
    text,                       // OBSERVE: what is seen in the highlighted region
    rule?,                      // RULE: the rule or reference value used
    so,                         // SO: the one inference this step adds
    check?,                     // CHECK: hedge, cross-check or trap
    board?: [lines],            // equations, e.g. the DBE calculation
    spectrum?: <spectrum id>,   // omit for a formula-only step
    zoom?: [hi, lo] | { x: [hi, lo], y: [hi, lo] },
    peaks?: [peak ids],         // highlighted in the spectrum and the table
    atoms?: [atom ids],         // ringed on the structure
    arrows?: [{ from, to, kind: "cosy" | "hsqc" | "hmbc" | "noe", bend?: 1 | -1 }],
    reveal?: { atoms?: [ids], bonds?: [bond ids] },   // the structure grows; nothing is drawn before it is deduced
    assign?: { <peak id>: "H-3" },                     // fills the running assignment table
    final?: true                // last step: shows the answer
  }]
}
```

Use nonblank string ids. Avoid leading `#` and Object prototype names. Peak ids must be unique across all spectra. Bonds without an id appear as soon as both atoms are revealed.

## Importing a peak list

`parse_nmr_peak_list` (CLI: `node server.mjs --parse peaks.txt`) reads literature-style text such as

```
1H NMR (400 MHz, CDCl3) δ 6.98 (dq, J = 15.6, 6.9 Hz, 1H), 7.60–7.68 (m, 5H); 13C NMR (101 MHz, CDCl3) δ 166.6, 128.9 (2C), 79.0 (1)
```

and returns `{ sources, spectra, notes, unparsed }` via MCP. The CLI writes only `{sources, spectra}` to stdout and sends the notes and unread fragments to stderr. Use `--parse peaks.txt --strict` to signal unread fragments with a nonzero exit code. The one source has `id: "given"` and the text verbatim as `covers`, for manual comparison. Check the imported fields before using them. It reads either order inside the brackets (`(1H, d, J = …)` or `(d, J = …, 1H)`), Chinese punctuation, `J = a, b Hz` lists, "d … of t", ranges (as `span`), `(2C)` / `×2` as carbon counts and a bare `(0)`–`(3)` as the number of attached H. Inspect `unparsed` and `note` for text the parser could not interpret. This parser targets literature-style lists, so check multi-line data and ambiguous annotations by hand.

## Data must be real

Every shift, J value and cross peak in a spec must come from the user's own spectra or peak list, or from a cited measured source listed in `sources`. Never fill a gap from memory and present it as measured. If a value is needed for the picture but the source does not give it, set `est` / `Jest` / `expected` so the page marks it, and say so in that step's `check`. Do not draw a spectrum type (NOESY, COSY ...) that the source does not contain. A spec without `sources` is rejected by validate and build. Only when the user explicitly accepts unverified data, set `unverified: true`; the page then shows a red "unverified" notice.

### How values are traced / 逐值溯源

`node server.mjs --audit spec.json` and the MCP validator produce one row per field frequency, shift or range, J and cross peak. The rows use **zero-based** source indices. The CLI and page show **one-based** numbers.

| Row status | What was checked |
|---|---|
| `measured` | Numeric text match. A shift must occur in `covers`. Both ends of a range must occur in the same record. A J must appear as a coupling in Hz. A field must have MHz in the label or coverage. |
| `derived` | A heteronuclear frequency is compatible with a quoted field using a gyromagnetic ratio. Field checks allow 2% or 1 MHz, whichever is larger. |
| `attributed` | A peak names a source with `src` but its number was not matched. Review the figure manually. |
| `paired` | The x and y coordinates occur as a pair in one source's `correlations` for this experiment. |
| `experiment` | Only the experiment is supported by name or an explicit spectrum attribution. Check the individual peak in the original. |
| `estimate` / `expected` | A declared drawing estimate (`est` or `Jest`) or a predicted 2D peak (`expected`). |
| `unmatched` / `unsourced` | A reported quantity failed its check. Both count towards `summary.unmatched`. |

Use a source's `id` in `src` to restrict the candidate list. A peak's sources must be a subset of its spectrum's sources. A spectrum-level attribution can identify a 2D experiment when its source describes it indirectly. Explicit attribution alone cannot create a numeric match.

Quote signed values as supplied. A quoted 6.978 matches 6.98 by rounding to the target precision. An integer target requires equality because JSON drops trailing zeros. The matcher distinguishes MHz, Hz and shifts but cannot resolve every ambiguity in prose, infer an atom assignment or verify a cited file online. A matching number could refer to a different peak. Integrals and multiplicities need independent review.

### Optional 2D evidence / 二维峰对

In `sources[]` add a `correlations` object keyed by uppercase experiment type. Record ordered **[F2, F1]** coordinates in ppm. The following extract is from the first two HSQC entries of [BMRB bmse000839](https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/bmse000839/bmse000839.str).

```json
{
  "id": "bmrb",
  "label": "BMRB bmse000839",
  "covers": "HSQC peak list, entries 1 and 2",
  "correlations": { "HSQC": [[2.496, 50.883], [2.002, 50.883]] }
}
```

Supply all relevant pairs once you list a map. A reported pair absent from those lists raises a warning even if both coordinates occur separately. COSY, TOCSY, NOESY and ROESY on like nuclei accept the mirror unless `symmetric: false`. Pairs assembled from a published assignment table should describe that derivation in `covers`. Never copy an unverified plot back into its own evidence.

## What validate checks

Run `validate_nmr_walkthrough` (or `node server.mjs --build ...`, which validates first) before you ship a new example. `build` refuses on any error and prints the warnings.

Errors (build refuses):

- `title`, a non-empty `spectra` array and a non-empty `steps` array are required.
- `lang`, if set, must be `"both"`, `"zh"` or `"en"`.
- Every atom needs `id`, `x`, `y`; ids (atom, bond, peak, spectrum) must be unique, and peak ids must be unique across all spectra.
- A step may not reference an unknown spectrum, peak, atom, bond id or arrow atom, and `assign` keys must be known peaks with a non-empty label.
- 1D spectra need `nucleus` and a `range` of two distinct numbers; 2D spectra need a `type` and `{nucleus, range}` on both axes; a 2D `ref` must point to a 1D spectrum of the same nucleus.
- Without `sources` the spec is rejected unless `unverified: true` is set (which only downgrades it to a warning and prints a red notice on the page).
- A blank `covers`, invalid `src`, duplicate source id or a URL outside HTTP(S).
- A reported 2D peak with no source for its experiment. A map containing only expected peaks does not count as a measured experiment.
- Invalid field types, non-positive numeric parameters, malformed zoom ranges, duplicate bonds, coincident endpoints or invalid bond orders.

Warnings (build still runs, but fix them):

- A peak whose `ppm` (1D) or `x`/`y` (2D) falls outside its spectrum range is drawn off-screen.
- Chemistry: the drawn structure does not match `formula`; an atom whose H count plus bond orders does not fit its valence; ¹H integrals above the formula's H count; more ¹³C signals (solvent aside) than carbons; a 2D cross peak that sits on no 1D peak (¹H ±0.03, ¹³C ±0.6 ppm).
- Provenance: a shift or J shown as measured that no source quotes; two peaks of one spectrum at the same δ; an `mhz` no source states; step prose that states an `est` / `Jest` value without a hedge (≈, about, typical ...) in the same clause.
- An arrow `kind` outside `cosy|hsqc|hmbc|noe`; a step with no `so` conclusion; a 1D peak never assigned; atoms or id-bearing bonds never revealed.
- More than one step marked `final`, or a last step that is not; an `answer` set while no step is `final` (so it never shows).
- Fewer than six steps (most problems need 8 to 16), and any bilingual field missing its `zh` or `en` half.

## Strict builds / 严格构建

Use `--strict` with `--build` or `--audit`, or pass `strict: true` beside `spec` to the validate and build tools. Warnings become errors. A normal audit also exits nonzero on errors or unmatched rows. The default build remains permissive about warnings. Both modes preserve the explicit evidence categories above.

Give a resolved multiplicity its complete J list and the spectrum frequency. If either is missing, the player omits fine splitting and the validator warns. Ranges always remain broad envelopes. Missing translations fall back to the available text.

Local MCP builds allocate unique default file names. An explicit local `output_path` ending in `.html` or `.htm` can replace that page. HTTP builds return the HTML in the response and never take a server-side output path.


## v2.0 Extensions (100% Backward Compatible)

- **Source integrity**: optional `sources[].digest` (`"sha256:..."`) verified by `audit()` when `covers` is a raw string.
- **Stereobonds**: `molecule.bonds[].stereo?: "up" | "down" | "either" | "aromatic"`.
- **DEPT-135 & HSQC-ME phase**: `peaks[].phase?: 1 | -1` draws inverted downward 1D peaks and two-color 2D contours.
- **Real experimental trace & image underlay**: optional `spectra[].trace` (LTTB `q16` compressed XY) and `spectra[].overlayImage: { src: "data:image/..." }`.
- **Quantum 2nd-order spin systems**: optional `spectra[].spinSystem: { spins: [ppm...], couplings: [[i, j, J_Hz]...], lw? }` enables the live `B₀ (60–800 MHz)` field slider.
- **Multimodal IR & HRMS**: optional `spectra[].kind: "ir"` (`peaks[].wn` in cm⁻¹) and `spectra[].kind: "ms"` (`peaks[].mz`, `adduct?`, checked against `formula` exact mass).
- **Interactive learning widgets on `steps[]`**:
  - `challenge?: { type: "pick-peak" | "pick-atom" | "calc-dbe", target, hint? }`
  - `candidates?: { count, engine? }` (progressive CASE isomer-funnel badge)
  - `karplus?: { jHz, A?, B?, C? }` (inline Karplus `³J(φ)` curve widget)
- **Graph-theoretic verification**: `validate()` runs BFS bond-path checks on HSQC/COSY/HMBC/H2BC/ADEQUATE/INADEQUATE arrows, DEPT `type` vs graph H-count checks, 1-WL topological symmetry & stereocenter detection, and returns structured `diagnostics` (JSON Pointer + code) alongside `errors` and `warnings`.

## v3.0 Pro Suite Extensions (100% Backward Compatible)

All v3.0 fields are optional; existing v2.0 specs require zero edits. Real-data provenance rules strictly apply (`simulated`, `predicted`, and `derived` data are NEVER counted as `measured`).

- **Top-level optional fields**:
  - `candidates?: [{ id?, name?, smiles?, molecule?, predicted1H?, predicted13C?, provenance?: { predicted: true, method? }, scores? }]`: candidate isomers for live empirical HOSE / DP4+ / uDP4+ / sDP4+ / Unified Verify comparison. If `predicted1H`/`predicted13C` are embedded, `provenance.predicted: true` is required (else `CANDIDATE_PREDICTION_UNTAGGED` warning).
  - `noe_restraints?: [{ id?, from, to, strength?: "strong"|"medium"|"weak"|"very_weak", intensity?, distanceA?, bounds?: [lo, hi], kind?: "NOESY"|"ROESY", phase?: 1|-1, src? }]`: NOE distance restraints for StereoFitter (`r^-6` ISPA) and violet dashed NOE arcs on the 2D molecule.
  - `exchange?: { sites: [{ ppm, pop, label? }], kEx?, tempK?, deltaG_kJmol?, bfMHz?, lwHz?, K?, simulated: true, method?: "McConnell-Bloch", note? }`: dynamic NMR (DNMR) exchange lineshape simulation configuration (must set `simulated: true`).
- **Spectrum-level optional fields (`spectra[]`)**:
  - Multi-nucleus support: `nucleus` supports `"1H" | "13C" | "19F" | "31P" | "15N" | "11B" | "29Si" | "2H"`, with IUPAC Ξ frequency ratios in `provenance.mjs` and optional `reference?: string` (e.g. `"CFCl3"`, `"85% H3PO4"`), `solvent?: string`.
  - Modern 2D experiments: `type` accepts `COSY`, `DQF-COSY`, `HSQC`, `HSQC-ME`, `HMQC`, `HMBC`, `TOCSY`, `NOESY`, `ROESY`, `EXSY`, `H2BC`, `INADEQUATE`, `ADEQUATE`, `1,1-ADEQUATE`, `DOSY`. Set `doubleQuantum: true` on INADEQUATE (or `type: "DOSY"`) to bypass 1D F1 projection matching. Optional `dosy?: { viscosity?, tempK?, solvent?, components? }`.
  - Raw time-domain FID: `fid?: { re: number[], im: number[], swHz?, sfo1MHz?, o1p?, grpdly?, simulated?: boolean, params?, src? }`. **Ground-rule guard**: a `fid` without a cited `src` MUST explicitly set `simulated: true`, otherwise `validate()` rejects with error `FID_UNSOURCED`.
  - Deconvolution & per-spectrum DNMR: `deconvolution?: { method?: "GSD-pseudo-Voigt", derived: true, r2?, rmsd?, components: [...] }` and optional `exchange?: { ... }`.
- **Peak-level optional fields (`peaks[]`)**:
  - `atoms?: string[]`: explicit peak → molecule atom ID links for exact bidirectional hover sync and Δδ comparison.
  - `couplings?: [{ to: peakId, J: number, label? }]`: explicit J-coupling partner arcs on 1D ¹H spectra.
  - `J_labels?: string[]`: heteronuclear coupling annotations (e.g. `["1J_CF"]`, `["2J_CF"]`, `["3J_CF"]`, `["4J_CF"]`).
- **Step arrow kinds**: `steps[].arrows[].kind` accepts `"cosy" | "hsqc" | "hmbc" | "noe" | "h2bc" | "adequate" | "inadequate"` (`h2bc`/`adequate`/`inadequate` check 1-bond heavy-atom connectivity in `chemistry.mjs`).
- **Vendor Binary I/O, NMRium & Publication Exporters**:
  - `import_nmr_file` reads Bruker TopSpin (`acqus`/`procs`/`1r`/`fid`), Varian/Agilent (`procpar`/`fid`), JEOL Delta (`.jdf`), NMRium (`.nmrium` v4), NMR-STAR, NMReDATA, JCAMP-DX, Bruker XML, and Mnova CSV.
  - `fetch_nmr_reference` supports `bmrb`, `nmrxiv`, `nmrshiftdb2`, `np-mrd`, and `pubchem`.
  - `verify_nmr_structure` runs unified HOSE shift prediction, Δδ comparison, DP4+ candidate scoring, fuzzy 4J/HMBC analysis, and NOE/Karplus stereochemistry.
  - `export_nmr_publication` exports publication experimental text (`acs`, `rsc`, `angewandte`, `markdown`, `latex`, `html`), NMRium v4 (`.nmrium`), spoiler-stripped blind Student Quiz Packs (`quiz`, with SHA-256 answer rubric), `nmredata`, `anki`, `marp`, `tex`, and `webcomponent`.
