# Acceptance evidence — version 0.1.0

Verified on macOS, ChemDraw 23.1.2.7, Mnova 15.0.0.34764 and Python 3.13.9. These are observed capabilities on this host, not a guarantee for every application version, license or chemical representation.

## Executed checks

| Area | Evidence | Result |
|---|---|---|
| Deterministic safeguards | 42 tests covering archive paths, symlinks, metadata, truncated FIDs, no source-directory writes, exact-boundary signed integration, normalization, candidate evidence, atom identity/order, and installer rollback | Pass |
| Native structures | Absolute tetrahedral stereo, charge, isotope and disconnected sodium/carboxylate; editable CDX reopened and exported MOL independently compared | Pass |
| Unknown stereochemistry | Unspecified imine double bond serialized explicitly as unknown; graph retained in ChemDraw and Mnova MOL before and after native save | Pass |
| Numbering | ChemDraw AtomID mapped to MOL records; numbered CDX reopened; Mnova molecular objects checked by indexed isomeric graph before and after saving | Pass |
| TLC measurements | Native plate with Rf 0, 0.5, 0.75 plus known-coordinate projection; lane, spot, style, dimensions and numbers survive reopen | Pass |
| TLC photos | Real UV photos transcribed locally: qualitative missing-front reconstruction has no numerical Rf; clearer left plate gives approximate 0.60 and 0.05 with explicit visual uncertainty | Pass with manual visual-estimation limits |
| Proton workups | Both supplied Bruker ¹H archives processed and reopened; source checksums unchanged | Pass |
| Native signal integrity | Lossless saving and annotation preserve all 65,536 intensity values and axis parameters exactly | Pass |
| Candidate control | Adding a deliberately wrong aldehyde leaves measured intensities unchanged; the reviewed report rejects it as the main compound | Pass |
| Proton measurements | Independent reviewer recomputed imine:methine:methyl areas 0.9966:1:3.0832; methyl doublet 6.602 Hz and methine line separations 6.511–6.694 Hz | Pass with overlap caveat |
| Carbon workup | Real BMRB alanine Bruker zgdc/WALTZ16 acquisition, installed CLI run outside source project, annotated native project reopened exactly, no proton normalization | Pass |
| Carbon reference | Main peaks 18.840917, 53.192189, 178.542963 ppm versus experiment reference 18.85, 53.20, 178.56 ppm; all errors <0.018 ppm within independent 0.05 ppm comparison gate | Pass |
| Deliverable rendering | Seven-page proton and four-page carbon reports rendered and inspected; spectrum, numbered structures, conclusions, region evidence and uncertainty are readable | Pass |
| Installation | Fresh user runtime and two skill folders installed; owned upgrade verified; launchers work from a directory outside source project | Pass |
| Skill metadata | Both Skill Forge generic validators pass; links and input examples checked | Pass; static validation only |

The carbon fixture is [BMRB bmse000028](https://doi.org/10.13018/BMSE000028), experiment 3, attributed to the Madison Metabolomics Consortium depositors. Its archive is CC0; [experiment-specific NMR-STAR reference](https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/bmse000028/bmse000028.str). ZIP SHA256: `c7427ca64356e53a435f8022d22c544613385f48336aa67f880458a7288b3310`. Fixture and private samples are excluded from the distribution.

## Independent execution comparison

A separate Sol Medium model context executed a direct-request baseline using the installed toolkit, then read both installed skills and repeated the same requests. Root graded the saved artifacts against a frozen ledger. Both conditions preserved an exact sodium/isotope/stereo graph, retained TLC zero versus unmeasured Rf, asked one focused clarification for an ambiguous name, and directed a 2D HSQC request outside the 1D pipeline. The skill run produced the native outputs on its first attempts. Baseline included sandbox and schema discovery failures before successful output.

This was a small, nonblind, sequential comparison in a shared worker context. Tool familiarity and setup carried over. Approximate 85 s versus 29 s execution times do not isolate a causal skill benefit. Native Mnova acceptance was executed separately through the installed launcher, not by this comparison worker.

## Scientific and operational limits

Methyl and possible-water tails in the proton example overlap. Changing the lower methyl boundary 1.585→1.595 ppm changes its normalized area 3.18→3.02. The report retains the chosen bounds and treats about 3.1 H as approximate. The carbonyl signal in the carbon fixture is weaker, about eight estimated noise standard deviations in height. Carbon areas are not carbon counts.

Interpretation and photo transcription come from Codex's evidence review. The CLI validates calculations and saved artifacts; it does not autonomously establish molecular identity, purity, impurity identity or absolute stereochemistry. Group unresolved signals and keep candidate contradictions visible. Ordinary 1D spectra cannot establish enantiomer identity. Adjacent line separations are not automatically coupling constants.

Raw 1D Bruker ¹H/¹³C is the supported acquisition envelope. 2D, unsupported vendors, coordination/polymer/query formats and enhanced relative stereochemistry require another workflow. Mnova must be idle before an isolated job. Native app modules/licenses and macOS automation permissions remain prerequisites; diagnostics do not infer licensing merely from installation. Mixed measured/qualitative TLC lanes share ChemDraw's plate-wide solvent-front line, so retain the explicit local-front uncertainty notes. No background service, upload or paid prediction dependency is installed.

Private run records, source PDFs, FIDs, photos, intermediate failures and full review notes remain in the development workspace. They are not in the installable ZIP.
