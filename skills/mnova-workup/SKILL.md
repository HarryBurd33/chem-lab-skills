---
name: mnova-workup
description: Inspect and work up complete raw 1D Bruker proton or carbon datasets in Mnova on macOS, then compare reviewed observations with supplied structures. Use for routine candidate checking and evidence-supported assignments. Use chemdraw-lab for standalone structure drawings and TLC.
---

# Mnova workup

For a read-only check of two saved `series.json` files use `nmr compare --expected FILE --actual FILE` with absolute paths. See [comparison limits](references/workup.md#compare-saved-exports). This check works offline without starting an application. A match confirms only the compared numeric evidence. New native jobs still require an independent save and reopen.

Set `launcher` to the absolute path of this skill's `scripts/chem-lab`. The default local path is `$HOME/.agents/skills/mnova-workup/scripts/chem-lab`. Use absolute file and job paths because the launcher starts in the shared runtime directory. Use `doctor` when diagnosing applications or dependencies. If Mnova is already running in a user-owned session, have the user save and close it before starting an isolated job. Reconcile uncertain or timed-out jobs from their saved files and logs before retrying.

1. Run `python3 "$launcher" nmr inspect "$dataset"` with the absolute path of the full acquisition directory or ZIP. Select a single experiment by its exact reported path when needed. If the supplied solvent conflicts with the recorded value, resolve it explicitly before running the workup. Record missing companion data and unsupported formats or dimensions as limitations.
2. Resolve supplied compounds to reviewed isomeric SMILES. Keep unspecified stereochemistry unspecified. Run `nmr run` into a new output directory outside the source. Supply each candidate as a separate `--candidate`. Read [the workup reference](references/workup.md) for the command, referencing and integration inputs.
3. Inspect the PDF, processing settings and measurements. Review phasing, baseline, artifacts, signal-to-noise, resolution, integration boundaries and reference identification before interpreting the data. Use explicit reviewed regions for integration and preserve overlapped or uncertain signals as grouped or unassigned. Report weak or poor-quality data as partial.
4. Compare the same measured evidence with every candidate. Keep observed shifts and areas distinct from expectations. Record supporting signals, contradictions, unassigned signals and missing evidence. Use consistent, contradicted or inconclusive conclusions, with explicit alternatives when the evidence cannot distinguish them.
5. Write the reviewed analysis JSON, then run `nmr report` into a new directory outside the original job. Use the verified 1-based candidate MOL atom indices for assignments. Inspect the annotated PDF and numbered ChemDraw previews for readability and verify that labels agree. Deliver the editable annotated Mnova project, PDF, numbered ChemDraw structures and measured and reviewed tables. Flag any issue that prevents visual or scientific acceptance.

The macOS Mnova 15.0.0.34764 adapter was exercised on real raw Bruker ¹H and public ¹³C acquisitions with exact saved spectrum readback. Chemical review is sample-specific. Keep FIDs and candidates local. Use 1D evidence for candidate compatibility, with explicit limitations for overlapping signals, impurities, purity and stereochemistry. A tabulated shift alone cannot identify an impurity.
