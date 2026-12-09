Pass one JSON object. Text fields accept a plain string or `{ "zh": "...", "en": "..." }` (use both). In text, `_{3}` is a subscript, `^{13}` a superscript and `**x**` bold.

```
{
  title, shortTitle?, formula?, prompt?, note?, answer?,      // answer is shown only on the step marked final
  sources: [{ id?, label, url?, covers }],                     // where the numbers were measured. covers is REQUIRED and should QUOTE the numbers the source gives
                                                               // (shifts, J, which 2D experiments, field strength): validate matches every value on the page against it.
                                                               // A value you computed from the source (J from line positions) goes in covers with its arithmetic.
                                                               // For the user's own spectra use the file or handout name as label (url optional). Sources are numbered 1, 2 ... on the page
  lang?: "both" | "zh" | "en",                                 // starting language, default both
  molecule: {
    atoms: [{ id, x, y, label?, el?, num?, numBelow?, numAt?: [dx, dy] }],  // x,y in any unit, y grows downward; label like "CH3"; label "" draws a bare vertex (ring carbons); numAt places the number, in px
    bonds: [{ a, b, order?: 1|2|3, id? }]                      // a bond WITH an id stays hidden until a step reveals it
  },
  spectra: [
    { id, kind: "1d", nucleus: "1H" | "13C" | ..., mhz?, range: [hi, lo], name?,   // mhz must be the measured field strength: multiplets are drawn at it
      peaks: [{ id, ppm, span?: [hi, lo],   // span: the source reports a range ("7.46–6.83, m"); ppm may then be omitted, the page shows the range
                mult?: "s|d|t|q|quint|sext|sept|m|br" or combos like "dq", J?: [Hz,...], nH?, type?: "CH3", intensity?, lw?, note?,   // note: the source's own annotation, kept as text
                est?: true,     // this shift is a typical literature value, not read from the cited spectrum: shown as "≈"
                Jest?: true,    // same for J: shown as "J ≈"
                src?: id | [ids] }]  // name the source explicitly when covers describes the value without quoting it
    },
    { id, kind: "2d", type: "COSY" | "HSQC" | "HMBC" | "TOCSY" | "NOESY", src?,   // some source must name this experiment (HSQC also matches HMQC, gHSQC, HSQC-ME)
      x: { nucleus, range: [hi, lo], ref?: <1D spectrum id drawn as projection> }, y: { ... },
      peaks: [{ id, x, y, label?, weak?, expected?: true }] }   // expected: predicted from the structure, not listed by the source: grey dashed ring, label gets "*"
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

Peak ids must be unique across all spectra. Bonds without an id appear as soon as both atoms are revealed.


## Importing a peak list

`parse_nmr_peak_list` (CLI: `node server.mjs --parse peaks.txt`) reads literature-style text such as

```
1H NMR (400 MHz, CDCl3) δ 6.98 (dq, J = 15.6, 6.9 Hz, 1H), 7.60–7.68 (m, 5H); 13C NMR (101 MHz, CDCl3) δ 166.6, 128.9 (2C), 79.0 (1)
```

and returns `{ sources, spectra, notes, unparsed }`. The one source has `id: "given"` and the text verbatim as `covers`, so every parsed value traces back by construction. It reads either order inside the brackets (`(1H, d, J = …)` or `(d, J = …, 1H)`), Chinese punctuation, `J = a, b Hz` lists, "d … of t", ranges (as `span`), `(2C)` / `×2` as carbon counts and a bare `(0)`–`(3)` as the number of attached H. Anything it cannot read is listed in `unparsed`; nothing is guessed.

## Data must be real

Every shift, J value and cross peak in a spec must come from the user's own spectra or peak list, or from a cited measured source listed in `sources`. Never fill a gap from memory and present it as measured. If a value is needed for the picture but the source does not give it, set `est` / `Jest` / `expected` so the page marks it, and say so in that step's `check`. Do not draw a spectrum type (NOESY, COSY ...) that the source does not contain. A spec without `sources` is rejected by validate and build. Only when the user explicitly accepts unverified data, set `unverified: true`; the page then shows a red "unverified" notice.

### How values are traced / 逐值溯源

`covers` is not decoration: it is the ledger the validator reads. For each value shown as measured:

| Value | Counts as traced when |
|---|---|
| a 1D shift or J | some number in a source's `label` or `covers` rounds to it at the value's own precision (source 6.978 → page 6.98 is fine, 6.99 is not), or the peak names the source with `src` |
| a 2D map | some source names that experiment (`HSQC` also matches `HMQC`, `gHSQC`, `HSQC-ME`; `COSY` matches `gCOSY`) or the spectrum has `src`. Peaks marked `expected` need no source |
| a spectrum's `mhz` | a source states that field strength; for ¹³C, ¹⁵N, ¹⁹F, ³¹P the proton frequency times the gyromagnetic ratio also counts (500 MHz → ¹³C 125.7) |

Numbers must stand alone: the 6 in `C6` is not a J of 6 Hz, while `7.0 Hz`, `7Hz` and `500 MHz` all count. `node server.mjs --audit spec.json` prints every value with the numbered source it was found in. Passing the audit proves each number appears in a source; it does not prove the assignment is right.

## What validate checks

Run `validate_nmr_walkthrough` (or `node server.mjs --build ...`, which validates first) before you ship a new example. `build` refuses on any error and prints the warnings.

Errors (build refuses):

- `title`, a non-empty `spectra` array and a non-empty `steps` array are required.
- `lang`, if set, must be `"both"`, `"zh"` or `"en"`.
- Every atom needs `id`, `x`, `y`; ids (atom, bond, peak, spectrum) must be unique, and peak ids must be unique across all spectra.
- A step may not reference an unknown spectrum, peak, atom, bond id or arrow atom, and `assign` keys must be known peaks with a non-empty label.
- 1D spectra need `nucleus` and a `range` of two distinct numbers; 2D spectra need a `type` and `{nucleus, range}` on both axes; a 2D `ref` must name a real spectrum.
- Without `sources` the spec is rejected unless `unverified: true` is set (which only downgrades it to a warning and prints a red notice on the page).
- A source without `covers`; a `src` that is not the `id` of a source; duplicate source ids.
- A 2D spectrum with peaks drawn as measured that no source names (see the table above).

Warnings (build still runs, but fix them):

- A peak whose `ppm` (1D) or `x`/`y` (2D) falls outside its spectrum range is drawn off-screen.
- Chemistry: the drawn structure does not match `formula`; an atom whose H count plus bond orders does not fit its valence; ¹H integrals above the formula's H count; more ¹³C signals (solvent aside) than carbons; a 2D cross peak that sits on no 1D peak (¹H ±0.03, ¹³C ±0.6 ppm).
- Provenance: a shift or J shown as measured that no source quotes; two peaks of one spectrum at the same δ; an `mhz` no source states; step prose that states an `est` / `Jest` value without a hedge (≈, about, typical ...) in the same clause.
- An arrow `kind` outside `cosy|hsqc|hmbc|noe`; a step with no `so` conclusion; a 1D peak never assigned; atoms or id-bearing bonds never revealed.
- More than one step marked `final`, or a last step that is not; an `answer` set while no step is `final` (so it never shows).
- Fewer than six steps (most problems need 8 to 16), and any bilingual field missing its `zh` or `en` half.
