# Third-party software and references

The installer obtains dependencies separately using the exact pins in
`pyproject.toml`. Installed wheels retain their own license files and notices.
Binary distributions may include components under additional terms. Refer to the
wheel's notices for the applicable terms.

| Dependency | Project license or notice | Primary source |
| --- | --- | --- |
| RDKit | BSD 3-Clause | [RDKit license](https://github.com/rdkit/rdkit/blob/master/license.txt) |
| NumPy | BSD 3-Clause and bundled component notices | [NumPy license and notices](https://github.com/numpy/numpy/blob/main/LICENSE.txt) |
| SciPy | BSD 3-Clause and bundled component notices | [SciPy license and notices](https://github.com/scipy/scipy/blob/main/LICENSE.txt) |
| Pillow | MIT-CMU and bundled component notices | [Pillow license](https://github.com/python-pillow/Pillow/blob/main/LICENSE) |

ChemDraw and MestReNova are separately installed proprietary applications.
The local adapters use their installed scripting interfaces. The package
contains original adapters, with no vendor scripts, SDK binaries or reference
PDFs bundled.

The native TLC writer uses the CDX/CDXML format definitions for
[plate](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TLCPlate.htm),
[lane](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TLCLane.htm) and
[spot](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/TLCSpot.htm) objects.
The [community ChemDraw skill](https://github.com/ZiChenWang114514/chemdraw-skill/tree/a38a350c3697218aa914856317e4753cda18ed17)
was consulted as an integration reference. Its code and assets are outside this
package.
