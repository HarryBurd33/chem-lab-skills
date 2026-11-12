---
name: chemdraw-lab
description: Draw and verify editable chemical structures in ChemDraw or reconstruct native TLC plates from a photograph, description, or measurements. Use for local ChemDraw deliverables that require molecular identity or observation checks. For raw NMR processing and candidate comparisons, use mnova-workup.
---

# ChemDraw lab

Set `launcher` to the absolute path of this skill's `scripts/chem-lab`. The default local path is `$HOME/.agents/skills/chemdraw-lab/scripts/chem-lab`. Run `python3 "$launcher" doctor` when diagnosing the installed application and dependencies. Use absolute paths for all input and output files because the launcher starts in the shared runtime directory.

## Draw a structure

1. Resolve the user's name, SMILES, structure file, reference image, or description to an explicit molecular graph. For an image, inspect every relevant bond, charge, isotope, and stereo marker before transcribing. Ask a focused question if plausible readings imply different graphs. Preserve stereochemistry that the source specifies and leave unspecified stereo unassigned.
2. Pass the reviewed isomeric SMILES as one argument. Use a new output directory.

   ```sh
   launcher="$HOME/.agents/skills/chemdraw-lab/scripts/chem-lab"
   results="/absolute/path/to/results"
   python3 "$launcher" draw --smiles 'c1ccccc1C(=O)O' \
     --title 'Reference structure' --out "$results/structure"
   ```

3. Read `manifest.json` and inspect `preview.pdf` for orientation, labels, clipping, and visually ambiguous bonds. The graph check compares the supplied graph with a molfile exported after reopening the native document. Deliver `native.cdx`, `native.cdxml`, and `preview.pdf`, with the graph result and any visual limitation.

## Reconstruct a TLC plate

1. Read [the input contract](references/input-contract.md). Review the photograph or description and transcribe the visible lane order, spot placement, morphology, and uncertainty into the JSON. Keep the original image. Check crop, contrast, perspective and baseline/front visibility. Use local baseline and front coordinates for each lane when they support a measurement. For an unmeasurable spot, retain an observed qualitative location and note.
2. Run the native round trip with a new output directory.

   ```sh
   observations="/absolute/path/to/reviewed-plate.json"
   python3 "$launcher" tlc --input "$observations" --out "$results/plate"
   ```

3. Compare `preview.pdf` to the source and verify each lane and spot, including faint, broad, or overlapping observations. Deliver the native files and preview with `spots.csv` and `spots.json`. Carry any supplied eluent, visualization method, and other observations that the schema lacks into the results summary. Record consequential uncertainties and any missing metadata.

ChemDraw 23.1.2.7 on macOS was exercised with stereo-, isotope-, and charge-bearing graphs and with editable native TLC from measured and visually transcribed photo observations. The photo step is visual review by Codex. Consult the input contract for coordination, polymers, relative stereo and other representations outside the verified molecular exchange. Keep work local and inspect a failed or timed-out job's existing files before retrying.
