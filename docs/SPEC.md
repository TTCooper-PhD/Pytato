# Pytato rebuild: specification

**Status:** Draft v0.2, 2026-12-26 (nine open decisions answered; see section 14)
**Owner:** TTCooper-PhD
**Audience:** the project team, contributors, and Claude Code (see `CLAUDE.md`)

This document records the decisions made during planning. Items that are not yet decided are collected in section 14 and marked **[OPEN]** where they appear. When a decision changes, edit this file in the same commit as the code.

---

## 1. Purpose

Pytato is a Python package for extracellular vesicle (EV) proteomics. Its main functions are:

1. **Publication-ready figures** for EV and dual-enzyme proteomics, in one consistent visual grammar.
2. **EV scoring**: assigning proteins to EV compartments and computing an enrichment/purity composition against curated, versioned annotations.
3. **Dual-enzyme mapping**: showing and testing how peptides from two enzymes, digested from the same protein, complement each other, including on protein topology.
4. **Statistics** for using evidence from one enzyme to inform confidence in the other.

Search engines are **not** the core. Pytato reads their output and offers thin optional command-line runners.

### Scope for v1

- **Species:** human only (UniProt reviewed proteome). A species field exists on every record so other species can be added as data later.
- **Benchmark contexts:** cell-culture conditioned media and plasma EVs.
- **Interfaces:** Python API first, command line second. No desktop GUI.

### Non-goals (v1)

- Writing a search engine.
- A desktop GUI (the old `gui/` folder is dropped).
- Rendering 3D structures (an optional ChimeraX export is planned late; see section 12).
- Non-human annotations.

---

## 2. Locked design principles

1. **UniProt accession is the primary key.** Gene symbol is for display only. Every record carries a species field.
2. **One canonical set of tables.** Everything downstream reads those tables, never engine-specific files.
3. **Geometry is separate from drawing.** A pure function turns data into shapes (positions, colours, labels). A renderer draws them. Layout is unit-tested without opening a figure.
4. **Every figure returns its data.** Each plot function returns the figure plus the tidy table and statistics behind it.
5. **Uncertainty everywhere.** Scores and compositions carry intervals, never a bare point estimate.
6. **Versions are part of the result.** Annotation release, panel version, UniProt release, package version, and engine versions are recorded with every output.
7. **Deterministic.** Every stochastic step takes a seed.
8. **No hidden state.** No network calls in constructors, no printing (use logging), no module-level mutable configuration.
9. **Not tested is not negative; not detected is not absent.** The data model and figures keep these distinctions explicit.
10. **User-friendliness is a requirement.** Everything a non-programmer needs (running figures, loading a named annotation set, contributing annotations) must work from a short script, a config file, or a spreadsheet template.

---

## 3. Data model

All tables are validated on input. Column names below are the working draft.

### 3.1 Identification tables

- **`psm` / `precursor`**: engine-level identifications. Key columns: `run_id`, `sample_id`, `enzyme`, `peptide_seq` (with modifications), `charge`, `score`, `q_value`, `pep` (if available), `rt`, `intensity` (if available), `is_decoy`.
- **`peptide`**: unique peptides per sample and enzyme, with confidence and intensity summaries.
- **`peptide_to_protein`**: mapping with positions. Key columns: `peptide_seq`, `protein_acc`, `isoform`, `start`, `end`, `is_unique` (to protein or protein group). Handles shared peptides and I/L ambiguity.
- **`protein`**: protein groups per sample, with q-values and quantities.

### 3.2 Sample metadata

`sample_id`, `enzyme`, `biological_sample` (links two digests of the same material), `acquisition` (`DIA` or `DDA`), `context` (`cell_media` or `plasma`), `isolation_method`, `culture_medium` (for cell media: `serum_free`, `EV_depleted_FBS`, or another user-defined medium), `viability` (for cell media), `species`.

**Culture medium is declared once, at project setup** (in the project config), not discovered later. The declaration sets the reference points for contamination QC (see section 7). Both serum-free and EV-depleted FBS workflows are supported, and so are other media with a user-supplied list of expected medium proteins.

### 3.3 Protein feature layer

Cached locally from UniProt, pinned to a release recorded in metadata:

- sequence (canonical and isoforms)
- topological domains, transmembrane regions, signal peptide, GPI anchor
- glycosylation, disulfide, and modified-residue sites

**Topology classes.** Domains map to three classes used in block figures:

| UniProt term | Class |
|---|---|
| Extracellular | EX |
| Lumenal (organelle) | EX |
| Transmembrane | TM |
| Cytoplasmic | IN |

EVs are assumed right-side-out. **The mapping must be reviewed by a domain expert before release** (the lumenal case especially). **Proteins without curated topology** are reported as "topology unknown" and are not drawn automatically in block figures. The user supplies a topology annotation (spreadsheet template, validated by `pytato check`) for those proteins. Topology annotations use the same layered, versioned release model as EV annotations (section 6.3): user over community over UniProt. The community can build out this layer over time, so the tool becomes adaptable to more proteins. An optional predictor adapter may be added later after a licence check.

### 3.4 Per-residue table (single source of truth for figures)

`protein_acc`, `isoform`, `position`, `enzyme`, `sample_id`, `metric_name`, `value`. Block figures, sequence maps, and any later 3D export are aggregations of this table. All figures key off the canonical UniProt sequence; isoform or model mismatches are flagged during mapping, never silently ignored.

---

## 4. Enzymes and in-silico digestion

- One **enzyme registry** file (YAML), one entry per enzyme: name, cleavage rule, exceptions, citation, default missed cleavages. Replaces the duplicated dictionaries in the legacy code.
- Starting point is `enzymes.md` from the legacy repo. Every rule gets a test against known digests, cross-checked with pyteomics.
- **Mass and m/z** follow the standard formulas: monoisotopic residue masses plus one water, and `m/z = (M + z * 1.007276) / z`. (The legacy code omitted both terms.)
- I/L are isobaric and are treated as equivalent for mapping. Mapping reports when this matters.
- **Observable region lane**: for each enzyme and protein, the stretches that can yield a peptide of detectable length and mass.
- Low-specificity enzymes (thermolysin, proteinase K) require digestion QC (section 8.4).
- **Digestion profiles.** A registry entry can carry an optional protocol profile: enzyme-to-protein ratio, time, temperature, and the empirical missed-cleavage rate and peptide-length distribution estimated from data. Limited digestion (for example thermolysin at 1:500 to 1:2000 for 30 to 60 minutes, tuned for longer peptides) does not follow the idealised cleavage rule, so the observable-region lane, in-silico digestion, and the dual-enzyme statistics use the empirical profile where one exists. Profiles are versioned and recorded in provenance.

---

## 5. Figure gallery

### 5.1 Shared grammar

- **Colour:** continuous scale is reversed viridis (yellow low, purple high), perceptually ordered and colour-vision safe. A diverging scale is a built-in option for signed metrics and p-values. Limits can be fixed so figures are comparable across samples.
- **Stacking:** the same protein can be layered across samples, enzymes, or EV profiles. Layout, lane order, and colour limits are identical across layers, and shared labels and colour bars appear once.
- **Output:** vector (SVG, PDF) with editable text, journal width presets (mm), bundled fonts (no platform-specific fonts), colour-vision-safe defaults.
- **Provenance sidecar** saved next to every figure (section 11).

### 5.2 Figures

| ID | Figure | Notes |
|---|---|---|
| F1 | **Three-block topology figure** | Three lanes (EX, TM, IN) separated by membrane lines. **Each block is one annotated domain** (a TM segment, an extracellular loop, a tail), placed in its lane. **Blocks always run N-terminus on the left to C-terminus on the right.** A block's colour is one metric (coverage, intensity, p-value) aggregated over the residues in that domain. Layers stack across samples/enzymes. Blocks are equal width by default, as in the design sketch; a length-proportional option is planned (see section 14). |
| F2 | **Linear sequence map** | Domain lane on top, enzyme A peptides above the axis, enzyme B below, optional observable-region lane, cleavage ticks, modification sites. |
| F3 | **Coverage composition bars** | A only, B only, both, neither, per protein and per panel. |
| F4 | **Topology coverage matrix** | Proteins × domain classes, coverage per enzyme. Summary figure for marker panels. |
| F5 | **EV compartment schematic** | See 5.3. |
| F6 | **Marker heatmap** | MISEV-style panel per sample. Absence calls are detectability-aware: "not detected" and "not detectable" look different. |
| F7 | **Purity/enrichment composition** | Per-class composition with uncertainty. |
| F8 | **Enzyme concordance** | Agreement of the purity composition between the two digests of the same sample. |
| F9 | **Study overlap** | UpSet plots (Venn for 3 or fewer sets) with overlap statistics. |
| F10 | **Evidence cards** | One page per marker protein: peptides, enzymes, scores, annotated MS2 mirror plots. |

Optional later: interactive HTML report; ChimeraX export (section 12).

### 5.3 EV compartment schematic (F5)

- Three concentric zones: soft **corona** (stacked translucent rings, so it stays fully vector), thin **membrane** band with a faint bilayer line, and **lumen**.
- Colour is the only data channel. The metric is a parameter (protein ID share, sequence coverage, mean intensity, p-value). Only the colour-bar label and limits change.
- Optional extras, off by default: value text beside each zone, counts, a "not to scale" note.
- Several EVs can be drawn side by side with a shared colour bar.
- Geometry is schematic unless area-proportional mode is requested.

---

## 6. EV annotations

Assignments of proteins to compartments (**corona**, **membrane-associated**, **luminal**, plus an explicit **unassigned**) are the project's core data asset. They are built by the team first and revised with community input.

### 6.1 Evidence, not labels

Each protein has an **evidence matrix** with a column per method. Each cell is positive, negative, or not tested:

- proteinase K shaving, with and without detergent control
- flow cytometry (surface epitopes)
- washes (for example high salt, carbonate) for loosely associated proteins
- proximity labelling (for example BioID), flagged separately because its meaning depends on where the bait sits

The compartment call is derived from the evidence by **versioned rules** (for example, "shaving-resistant and wash-resistant implies luminal or integral"). Conflicts are flagged, never silently resolved.

### 6.2 Record fields

`protein_acc`, `species`, `compartment_fractions` (corona, membrane-associated, luminal, unassigned; summing to 1), `evidence` (per method), `source` (DOI, PXD, or lab ID), `context` (`cell_media` or `plasma`, isolation method), `confidence_tier`, `status` (`provisional` or `reviewed`), `release`.

### 6.3 Layers and releases

- **Precedence:** user-imported annotations override community ones, which override baked-in ones. Output always shows which layer each assignment came from.
- **Named, immutable releases:** `annotations="Pytato_EVs_2026"`. Revisions get new identifiers (`Pytato_EVs_2026.1`). A bare name resolves to the latest revision, and **the exact revision used is printed and saved in provenance**.
- Each release has a changelog and a citable DOI.
- **Annotation coverage** is reported per sample (for example, "70% of identified proteins have an assignment").
- Provisional calls carry a visible marker in figures.
- **Multi-compartment proteins: fractional assignment.** Each protein carries a fraction per compartment plus an unassigned fraction. This allows **overlap filtering**: a user can restrict an analysis to compartment-exclusive proteins (fraction at or above a user-set threshold in one compartment). Compartment counts in figures can use either exclusive proteins only or fraction-weighted counts, and the figure states which. A one-label mode (dominant compartment) is available as a simple option. How fractions are derived from the evidence matrix, and the default exclusivity threshold, are still to be designed (section 14).

### 6.4 Contribution

Contributors fill in a spreadsheet template. `pytato check <file>` validates it and explains what to fix. A reviewer merges it. No Git or coding skills are needed to contribute.

### 6.5 Licensing and governance

- Code: Apache-2.0 (existing licence). Data: CC0 or CC-BY, separate from code. Contributors confirm they may share the data.
- v1 data is small and conservative. Community additions stay provisional until reviewed.
- **Avoid circularity:** studies used to build annotations are not used to validate the purity score. Benchmark studies are held out.

---

## 7. EV purity / enrichment index

- Panels are versioned data, not code. Starting classes follow the MISEV2023 categories (to be checked against the paper when built): membrane-bound EV markers, cytosolic EV markers, co-isolated non-EV proteins (lipoproteins, albumin, immunoglobulins, complement), intracellular compartment markers, and secreted proteins. Corona is its own class, separate from co-isolated contaminants.
- **Context-dependent weights:** a class × context matrix, with the context declared at analysis time (`context="plasma"` or `"cell_media"`). The same protein can carry different weights without duplicating the dictionary.

  | Context | Main background |
  |---|---|
  | plasma | lipoproteins (APOB, APOA1/2, APOC, APOE), albumin, immunoglobulins, complement, fibrinogen, platelet and red-cell proteins |
  | cell media | serum proteins (bovine if EV-depleted FBS; supplements if serum-free), debris and apoptotic-body proteins, secreted/matrix proteins |

- **Output is a breakdown first.** The primary result is a per-class composition with bootstrap uncertainty. A single scalar index may be derived from it. It is called an **enrichment index relative to the panel**, never an absolute purity. Mixture deconvolution is a candidate alternative to test.
- **Scoring unit:** unique peptides or protein groups, weighted by intensity when quantification exists and by peptide count otherwise.
- **Contamination reference from the declared medium.** The culture medium declared at project setup (section 3.2) defines the contamination QC reference. For EV-depleted FBS, the bovine reference proteome is included in the mapping (and recommended in the search database), and **peptides that also match a bovine homolog are flagged**, so serum carry-over is not mistaken for human corona proteins. For serum-free media, the expected supplement proteins (for example BSA, insulin, transferrin) are flagged instead. Other media use a user-supplied list. Plasma uses the plasma background panel.
- **Enzyme concordance** of the composition between two digests is a built-in QC.
- **Normalisation to an EV marker set** is offered as an alternative to total-intensity normalisation, since albumin or apolipoproteins can dominate totals.

### 7.1 Validation data

- **Existing data first.** Public EV proteomics datasets plus the lab's own **Mag-Net vs ultracentrifugation (UC) vs raw plasma** comparison give a pragmatic first test. At minimum the index should separate raw plasma from EV-enriched preparations, and the class composition should move in the expected direction (for example, lower lipoprotein and albumin fractions after enrichment). The relative ranking of UC and Mag-Net is not assumed in advance.
- **A purpose-designed experiment is feasible and preferred** for the final benchmark. Draft elements, still to be designed (section 14): dual-enzyme digests of the same samples; proteinase K with and without detergent, and washes, to build and test annotations; a purity gradient in each context (an isolation-method series or SEC/density fractions for plasma; differential-centrifugation pellets for cell media); both culture-medium types; replicates.
- **Annotation-building and benchmark samples are separated up front** (held out), as in section 6.5.

---

## 8. Dual-enzyme statistics

The dual-enzyme search workflow targets **DIA data**. Everything else in the package (digestion, annotations, purity scoring, figures) is acquisition-agnostic, and the canonical tables carry an `acquisition` field instead of assuming one mode.

### 8.1 Three tiers (in increasing risk)

1. **Gated search.** Enzyme-A proteins at 1% protein FDR define the enzyme-B database, with matched decoys that account for the first-stage selection.
2. **Posterior-based.** The enzyme-A protein posterior is the prior for enzyme-B peptide posteriors, and q-values are computed from the combined posterior. This replaces a hand-set "lower threshold".
3. **Joint protein model.** A latent protein-presence variable with enzyme-specific peptide emission and predicted detectability.

### 8.2 Validation (required before any claim)

- Entrapment database experiments with empirical false discovery proportion.
- Calibration plots at peptide and protein level.
- Simulations from in-silico digestion with known truth.
- Sensitivity analysis on prior strength.
- Held-out benchmark datasets.

### 8.3 Related analyses

- **Detectability-aware absence calls:** combine observable peptides per enzyme with a detectability model to separate "absent and detectable" from "absent, uninformative".
- **Topology-aware tests:** for example, whether enzyme B contributes disproportionately to extracellular or TM-adjacent regions, with a permutation null that respects peptide lengths.
- **Protease-protection module:** classify proteins as surface-exposed, luminal, or ambiguous from proteinase K shaving data.
- **Enzyme advisor:** predict which enzyme pairs best cover a user-supplied protein list.

### 8.4 Digestion QC

Per enzyme: missed-cleavage rate, observed cleavage-site logos versus the configured rule, peptide length and charge distributions.

---

## 9. Dataset registry (later phase)

- Entries: DOI, PXD accession, species, biofluid or cell source, isolation method, instrument, engine, the authors' FDR level, identifiers, and abundances where available.
- Storage: a manifest in the repository plus data files on Zenodo, fetched on demand and checksum-verified.
- Harmonisation: map to the current UniProt release (accessions get retired), collapse isoforms and protein groups consistently.
- Overlap figures state the caveat that studies used different engines, databases, and FDR levels, and report Jaccard and hypergeometric enrichment against a stated background.
- Vesiclepedia and ExoCarta are starting sources; check their terms before redistributing.

---

## 10. Engine integration

- **Readers** convert engine output to the canonical tables through a small, documented reader interface. Each reader is mostly a declarative column-mapping file (engine column to canonical column, plus any value transforms), so a new converter does not require deep programming. Each reader ships with a tiny fixture file and a test.
- **First readers: DIA-NN, MaxQuant, AlphaPept. Later: PEAKS and Proteome Discoverer.** Once the framework exists, converters for further tools can be added as they arise, including by the community.
- **Runners** (optional, thin): `pytato run <engine> ...` builds the command from a config, records the engine version and exact arguments, and passes extra flags through. Commands are built as **argument lists**, never shell strings. Runners are separate from the core so the core is testable with no engine installed.
- Notes on tools: DIA-NN's licence is not a standard open-source one and distinguishes academic and industry editions, so it is an optional adapter only, never bundled. alphaDIA (open source DIA engine) and Sage are further candidates. A generic mzTab/mzIdentML reader is a possible fallback for tools without a dedicated reader. Runners cover the tools that have a command-line interface, starting with DIA-NN.
- **AlphaNovo** (de novo sequencing with database expansion, Apache-2.0) is an optional adapter, possibly useful for non-tryptic digests. It needs recent Python and PyTorch and must stay an optional extra.

---

## 11. Provenance and reproducibility

- A sidecar JSON is written automatically next to every figure: package version, config, input checksums, annotation release, panel version, UniProt release, engine versions, seeds, and the plotted data.
- `pytato reproduce <sidecar>` regenerates the figure.
- A **methods-text generator** writes a draft methods paragraph from the sidecar.
- Users never need to open a sidecar to use the package.

---

## 12. Package architecture (proposed)

```
src/pytato/            (PyPI distribution name: PytatoDIA; import name see section 14)
  io/        readers and optional runners
  digest/    enzyme registry, digestion, mass, coverage
  features/  UniProt fetch/cache, topology, per-residue tables
  stats/     fdr, multi_enzyme, entrapment, calibration
  ev/        annotations, panels, contexts, purity
  registry/  manifest, fetch/cache, harmonisation, overlap
  viz/       grammar, geometry, render, figures
  cli.py     config.py
tests/       unit tests, tiny fixtures, golden figure data
docs/        SPEC.md and user documentation
```

Proposed tooling (confirm before adopting): Python 3.10+, `src` layout, `pyproject.toml`, `uv`, `ruff`, `pytest`, `pre-commit`, GitHub Actions CI, type hints throughout, input validation of the canonical tables. Digestion and mass are cross-checked against pyteomics, not re-implemented from memory.

**Optional late modules:** a ChimeraX export (per-residue attribute files plus a `.cxc` script; Pytato never bundles ChimeraX), an interactive HTML report, and an AlphaNovo adapter.

---

## 13. Phases

| Phase | Deliverable |
|---|---|
| 0 | This spec, `CLAUDE.md`, repository skeleton, legacy archived |
| 1 | Packaging, CI, canonical tables, enzyme registry, corrected digestion and mass |
| 2 | Protein feature layer: UniProt fetch and cache, peptide-to-protein mapping, per-residue coverage |
| 3 | **Flagship figures:** three-block figure (F1), sequence map (F2), EV schematic (F5), shared grammar |
| 4 | EV annotations v0, purity composition, EV figures (F6 to F8) |
| 5 | Dual-enzyme statistics and validation |
| 6 | Registry and overlap figures |
| 7 | Readers (DIA-NN, MaxQuant, AlphaPept first; PEAKS and Proteome Discoverer later) and optional runners, developed in parallel as independent modules |
| 8 | Optional exports, documentation, release, publication |

Definition of done for each phase: tests pass, behaviour is documented, and this spec is updated.

---

## 14. Decisions log and open items

### Resolved (2026-12-26)

1. **Package name:** the PyPI distribution stays **PytatoDIA** and continues the existing release line (the last legacy release is 0.6.0). The name suggests DIA only, so the README must state clearly that figures, annotations, and scoring are acquisition-agnostic.
2. **Acquisition mode:** the dual-enzyme search workflow targets DIA data. Other functions are acquisition-agnostic (section 8).
3. **Culture medium:** serum-free, EV-depleted FBS, and other media are all supported. The medium is declared at project setup and sets the contamination QC reference (sections 3.2 and 7).
4. **Block figure unit:** one block per annotated domain, N-terminus on the left to C-terminus on the right (section 5.2, F1).
5. **Multi-compartment proteins:** fractional assignment, enabling compartment-exclusive filtering (section 6.3).
6. **First test proteins:** CD81 (tetraspanin), ITGB1 (single-pass), SLC2A1 (12-pass transporter), CD59 (GPI-anchored).
7. **Readers:** DIA-NN, MaxQuant, and AlphaPept first; PEAKS and Proteome Discoverer later; a converter framework so more can be added (section 10).
8. **Proteins without topology or annotation:** the user supplies them; the community builds the shared layers over time (sections 3.3 and 6.3).
9. **Benchmark data:** existing public datasets plus the lab's Mag-Net vs UC vs raw plasma data first; a purpose-designed experiment is feasible (section 7.1).

### Still open

- **A. Import name.** Whether the Python import stays `pytato`. Check for conflicts with other packages before the first release (I recall an unrelated project with a similar name, not verified).
- **B. Block width.** Equal width (as in the sketch) is the default. Decide whether length-proportional width is offered and how very long domains are shown.
- **C. Fractions.** How compartment fractions are derived from the evidence matrix, and the default threshold for "compartment-exclusive".
- **D. Topology class mapping** (section 3.3, Lumenal counted as EX) needs expert review.
- **E. AlphaPept role.** As I understand it AlphaPept is mainly a DDA engine, while alphaDIA is its DIA counterpart. Confirm the intended role of each and whether alphaDIA should also get a reader.
- **F. Experiment design** for the purpose-built dataset: conditions, replicates, enzymes, shaving and wash series, held-out split.
- **G. Reader framework details:** declarative mapping files only, or also Python plugins for awkward formats.
- **H. First rebuild version number** and rewriting the PyPI description (the current one still has placeholder text).

---

## 15. Legacy lessons (do not repeat)

The legacy code is archived on the `legacy` branch (tag `v0-legacy`) and used as reference only. Problems found in the audit:

- The filtered FASTA from the first search was never used in the second search.
- Command-line arguments referenced attributes that did not exist; confidence levels were passed as q-value thresholds.
- m/z omitted the water and proton terms.
- `self.rule` and `self.exception` were used but never defined.
- The enzyme rule dictionary was duplicated and had diverged.
- A pandas regex default change broke a string-cleaning step.
- Shell commands were assembled as strings with `shell=True`.
- Platform-specific fonts were hardcoded in plots.
- Documentation promised features that did not exist.
