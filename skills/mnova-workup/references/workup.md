# 1D NMR workup reference

## Commands and inputs

```sh
launcher="$HOME/.agents/skills/mnova-workup/scripts/chem-lab"
dataset="/absolute/path/to/bruker.zip"
results="/absolute/path/to/results"
python3 "$launcher" nmr inspect "$dataset"
python3 "$launcher" nmr run --input "$dataset" --candidate 'CCO' --out "$results/workup"
```

For multiple experiments, use `--experiment` with the exact path from `nmr inspect`. Use `--solvent` for a user-supplied value. The manifest records both supplied and acquired values, and a conflict stops the run. Repeat `--candidate` for alternatives. The run imports the complete copied acquisition through Mnova and records application processing settings. It requests baseline correction unless `--no-baseline` is given. Use the reviewed spectrum and log to assess those settings. Processing changes require a new workup directory. Reviewed region changes alone can be made in a report.

`--reference` accepts a JSON object with finite ppm values `observed` and `target`, and a nonempty `reason` identifying the observed signal and the reference convention. Apply it only when the signal and convention are supported by the evidence. With no reference argument, inspect the imported axis and record that no explicit shift was requested.

`--regions` accepts a JSON array of nonoverlapping integration regions. Each has finite `from` and `to` ppm bounds and a unique nonempty `label`. Bounds can be in either order. Optional `role` is `analyte`, `solvent`, `unassigned` or `possible_impurity`. A justified positive `protons` count may accompany a ¹H region. `--normalize <label>` uses one positive-area analyte region with a justified proton count to scale the analyte areas. Choose it after reviewing overlap and signal quality.

```json
[
  {"label": "H-A", "from": 3.50, "to": 3.75, "role": "analyte", "protons": 2},
  {"label": "Unresolved region", "from": 1.00, "to": 1.35, "role": "unassigned"}
]
```

Use `manifest.json`, `native-result.json`, and `request.json` for metadata and processing provenance. Review `workup.mnova`, `spectrum.pdf`, `series.json`, `measurements.json`, `peaks.csv`, and `integrals.csv`. The custom series export avoids the malformed built-in JSON observed in the tested Mnova version. The native save must reopen with the same ppm grid, frequency and real-valued spectrum. Local-maxima peak suggestions and signed areas require interpretation. Keep the original workup when making downstream reports.

## Compare saved exports

Run the following for an existing pair. Both paths must be distinct regular files.

```sh
python3 "$launcher" nmr compare --expected "$results/workup/series.json" \
  --actual "$results/workup/readback/series.json"
```

The command returns JSON. Exit 0 means the nucleus, acquisition frequency, ppm start and step, and all sample values agree. Exit 1 means valid data differ. Check `metadata_mismatches` even if `values_identical` is true. `first_difference_index` counts from zero and indicates the first missing point when one series is a prefix. The maximum absolute difference is null for unequal lengths or subtraction overflow. The latter sets `difference_overflow` to true.

Exit 2 means the comparison failed. Check the error on standard error. JSON input must have unique fields and finite numbers. Both measurement and readback require at least four numeric samples on a valid descending grid. Text, booleans and integer samples that lose precision when converted to binary64 fail validation.

Equality uses parsed binary64 numbers without a tolerance. Different decimal spellings can represent the same number. Other metadata and file bytes are outside this check. Confirm both file origins, the native save and reopen record, and the scientific interpretation separately.

## Annotated report

```sh
review="/absolute/path/to/reviewed-analysis.json"
python3 "$launcher" nmr report --job "$results/workup" \
  --analysis "$review" --out "$results/report"
```

Codex supplies the reviewed interpretation in the analysis JSON. Required fields are:

- `summary` is a concise lab-report-style results string.
- `quality_review` records `phase`, `baseline`, and `referencing`, each `acceptable` or `needs_review`.
- `candidate_assessments` contains one assessment per candidate in the original workup. Each entry has the 1-based `candidate` ID, a `conclusion` of `consistent`, `contradicted` or `inconclusive`, and string arrays `support`, `contradictions` and `limitations`. The conclusion requires at least one item in its corresponding array. A `consistent` assessment also requires acceptable phase, baseline and referencing and an empty contradictions array. Supply an empty assessment array for a workup with no candidates.

Optional `regions` use the run format and can add nonempty `assignment` and `evidence` strings. For a mapped assignment, supply `candidate` and a unique list of `atoms` using the 1-based atom order in the original workup's `candidate-N/input.mol`. The candidate number matches its order in the workup. Inspect that atom order before assigning indices. The optional `normalize` names the reviewed proton reference region. Optional `unassigned` and `references` are arrays of strings. Missing reviewed regions or quality that still needs review gives a partial analysis status.

Optional `multiplets` has one object per reviewed multiplet with a unique `label`, an existing integration `region` label, a reviewed `multiplicity` string, a `peak_ppm` array and an `evidence` string. Every selected line must lie in the region and match a distinct measured local maximum within one sample spacing. An empty array of peaks retains an unresolved observation without separations. The output `line_separations_hz` gives every adjacent selected-line difference multiplied by the recorded frequency in MHz. Report J only if the coupling model and spectrum justify interpreting those separations as coupling constants.

Illustrative analysis for a one-candidate job with unresolved overlap. Replace every observation with the reviewed evidence for the actual sample.

```json
{
  "summary": "The reviewed region overlaps another signal. The candidate remains inconclusive.",
  "quality_review": {"phase": "acceptable", "baseline": "acceptable", "referencing": "acceptable"},
  "candidate_assessments": [
    {"candidate": 1, "conclusion": "inconclusive", "support": [], "contradictions": [],
     "limitations": ["The region needed to test the candidate is unresolved."]}
  ],
  "regions": [
    {"label": "Overlap A", "from": 1.00, "to": 1.35, "role": "unassigned",
     "evidence": "The two contributions cannot be integrated independently."}
  ],
  "multiplets": [
    {"label": "Unresolved A", "region": "Overlap A", "multiplicity": "unresolved",
     "peak_ppm": [], "evidence": "Individual analyte lines could not be isolated."}
  ]
}
```

The report saves `annotated.mnova`, `annotated.pdf`, `report.md`, the reviewed analysis and measurement JSON, and peak, integral, assignment and multiplet CSV files. Candidate subdirectories `candidate-N-chemdraw` contain numbered editable `native.cdx` and `native.cdxml`, a PDF preview and `numbering.json`. The saved annotated project must reopen with exactly matching measured points and axis metadata and with verified candidate graphs and atom numbering. Inspect the manifest, annotated PDF and numbered previews for clipping and label agreement before delivering them. If a necessary reference or processing change emerges during review, create a new workup first.

## Scientific review

- Compare **integrated ¹H signal area** with proton counts. Peak height is useful for display and signal picking. Select a defensible resolved reference region for normalization, retain raw areas and exact integration bounds, and leave overlapped components grouped when their contributions cannot be measured independently.
- Assign multiplets and J only where the lines and coupling model support them. The n+1 shortcut applies to first-order splitting by equivalent neighboring spins. Preserve complex, second-order and unresolved multiplets. OH/NH signals can broaden, shift, or disappear with exchange.
- Review distinct ¹³C environments, symmetry, accidental overlap, weak or quaternary signals, solvent splitting, and decoupling. Ordinary broadband-decoupled carbon intensities do not supply quantitative carbon counts.
- Mark residual solvent, water, possible contaminants and artifacts with their evidential status. Use whole patterns and solvent-specific references. The quick sheet's impurity values apply to CDCl₃. Preserve disputed signals and explain any exclusion from analyte integration.
- The supplied references give 7.27 ppm and 7.26 ppm for residual CHCl₃. Choose and cite a justified convention for the actual experiment. Record the observed and target shifts, keep the reference independent of candidate fit, and avoid averaging the two values.
- Compare expected and measured features separately for every candidate. Report contradictions and missing evidence alongside supporting observations. Keep uncertain labels and alternatives visible. Conclude inconclusive when overlap, quality, or missing experiments prevent discrimination.
- If a mixture ratio is requested and isolated signals justify it, divide each integral by its contributing proton count and normalize those quantities across the included components. Document omitted components and assumptions. Present the result as a conditional composition estimate.

## Reference provenance

The local course chapter *20 - NMR Spectroscopy*, §20.4 (PDF pp. 15–21), covers coupling and first-order limits. §20.5 (p. 22) covers proton integration, §20.7 (p. 24) carbon decoupling, and §20.8 (pp. 25–26) deuterated solvents and the 7.27 ppm convention. *Useful NMR Info*, PDF p. 1, provides the CDCl₃-specific impurity table and 7.26 ppm convention. PDF p. 2 provides the checklist for reporting, overlap, exchange and optional mixture calculations. The source PDFs are retained with the user.
