# ChemDraw and Mnova lab tools

`chemdraw-lab` produces editable structures and native TLC plates. `mnova-workup` processes raw 1D Bruker ¹H and ¹³C datasets and assembles reports from reviewed analysis. Both skills use the local `chem-lab` runtime and installed macOS applications.

## Use with Codex

After installation, ask Codex to use `chemdraw-lab` to draw a structure or reconstruct a TLC plate, or `mnova-workup` to process a raw dataset and check a candidate. Supply local file paths, the solvent, and reviewed connectivity where known. The skills guide the review; the CLI supplies reproducible native application operations.

## Install locally

The pinned dependencies require Python 3.12 or newer. Local installation and the offline regression workflow use Python 3.13 on Apple Silicon. From the project root, run the first command for a read-only plan, then apply it. Substitute the path to your local Python 3.13 executable for the example path.

```sh
python3 scripts/install_local.py --python /opt/anaconda3/bin/python
python3 scripts/install_local.py --python /opt/anaconda3/bin/python --apply
```

The installer builds a fresh environment with the pinned dependencies, then places the shared runtime in `~/.local/share/chem-lab` and both skills in `~/.agents/skills`. It refuses to replace unrelated or locally modified destinations. To use local wheels, supply `--wheelhouse /absolute/path/to/wheels`. Add `--offline` to disable package indexes. The wheel directory must also provide compatible build dependencies.

## Run the tools

Pass absolute paths for all files and job directories. Launchers change to the runtime directory, and each output directory must be new. Use separate sibling directories for the original workup and its report.

```sh
draw_cli="$HOME/.agents/skills/chemdraw-lab/scripts/chem-lab"
nmr_cli="$HOME/.agents/skills/mnova-workup/scripts/chem-lab"
results="/absolute/path/to/results"
dataset="/absolute/path/to/bruker.zip"
tlc_observations="/absolute/path/to/plate-observations.json"
review="/absolute/path/to/reviewed-analysis.json"

python3 "$draw_cli" doctor
python3 "$draw_cli" draw --smiles 'C[C@H](O)C(=O)O' --out "$results/structure"
python3 "$draw_cli" tlc --input "$tlc_observations" --out "$results/plate"
python3 "$nmr_cli" nmr inspect "$dataset"
python3 "$nmr_cli" nmr run --input "$dataset" --candidate 'CCO' --out "$results/workup"
python3 "$nmr_cli" nmr report --job "$results/workup" --analysis "$review" --out "$results/report"
```

Use `--experiment` with the exact experiment path from inspection when a dataset contains several experiments. Before either Mnova command, save and close any existing user-owned Mnova session. The runner starts an isolated instance. If a native operation times out, reconcile its output and logs before retrying.

- Structures and TLC return `native.cdx`, `native.cdxml` and `preview.pdf`. TLC also returns the observation tables. For a name, image, description or another structure format, Codex first resolves the source to reviewed SMILES. For a TLC photo, Codex visually transcribes the observations. See the [ChemDraw input contract](skills/chemdraw-lab/references/input-contract.md).
- A workup returns `workup.mnova`, a spectrum PDF, the measured series, tables and acquisition and processing provenance. The report takes reviewed analysis and produces an annotated project and PDF, numbered editable ChemDraw candidate files, and analysis, peak, integral, assignment and line-separation tables. See the [NMR workup and report inputs](skills/mnova-workup/references/workup.md).
- Review the PDF and manifest for every native deliverable. The report checks exact spectrum readback and candidate graph and atom numbering. Codex supplies the interpretation and checks phase, baseline, referencing, overlap and the visual annotations. Review the limits of any candidate conclusion.

## Check saved spectra offline

Version 0.2.0 can compare two existing series exports without opening either application or writing a job. For a completed workup use the original export and its separately saved readback.

```sh
python3 "$nmr_cli" nmr compare --expected "$results/workup/series.json" \
  --actual "$results/workup/readback/series.json"
```

The exit code is 0 for agreement, 1 for a valid difference and 2 for invalid input. The JSON result identifies metadata differences, the first differing sample by zero-based index and both point counts. Read the [comparison limits](skills/mnova-workup/references/workup.md#compare-saved-exports) before interpreting a match.

## Tested scope

ChemDraw 23.1.2.7 native checks exercised structure identity and stereochemistry, and native TLC from measured and visually transcribed photo observations. Mnova 15.0.0.34764 native checks exercised raw Bruker ¹H processing and exact save/reopen readback. The public L-alanine ¹³C fixture also passed native processing and exact readback. Chemical assignment validation is a separate step. [BMRB fixture bmse000028](https://doi.org/10.13018/BMSE000028)

The package handles supported molecular graphs and raw Bruker 1D ¹H/¹³C candidate checking. Enhanced relative stereo, unsupported coordination and polymer formats, and 2D processing are outside the tested exchange. Reported adjacent line separations require a coupling interpretation before use as J. The workflow supports candidate compatibility and explicit uncertainty.

To run the checkout's tests after a default installation, run this command from the repository root:

```sh
"$HOME/.local/share/chem-lab/.venv/bin/python" -B -m unittest discover -s tests
```

For a custom runtime directory, use that directory's `.venv/bin/python`. The [original acceptance record](EVIDENCE.md) lists the historical test count and native checks. The installer stages the skills and runtime.

Installed and validated on the development host. See [acceptance evidence](EVIDENCE.md) for the executed checks and their limits.

## License

The repository is publicly readable with all rights reserved for the original code and documentation. See [LICENSE](LICENSE) and [third-party notices](THIRD_PARTY.md). Native applications require their own licenses.
