# CLAUDE.md: working rules for this repository

Read this file and `docs/SPEC.md` at the start of every session. `docs/SPEC.md` is the source of truth for scope and design. If the two disagree, stop and ask.

## What this project is

Pytato is a Python package for extracellular vesicle (EV) proteomics. Its core is publication-ready figures, EV compartment annotations and scoring, and dual-enzyme mapping (peptides from two enzymes digested from the same protein). Search engines are optional external tools. v1 is human-only, with two benchmark contexts: cell media and plasma EVs. The dual-enzyme search workflow targets DIA data, while everything else is acquisition-agnostic. The PyPI distribution name stays PytatoDIA.

## Status

Rebuild in progress on the `rebuild` branch. Nothing from the legacy code is trusted.

## Legacy code

- The old code lives in `../Pytato-legacy` (a git worktree of the `legacy` branch) and as tag `v0-legacy`.
- It is **reference only**. Read it to understand intent. **Do not copy code from it.** Re-derive each function from the spec and write a new test for it.
- Known legacy defects are listed in `docs/SPEC.md` section 15. Do not reproduce them.
- Never edit files in the legacy worktree.

## Commands (proposed, confirm when tooling is set up)

```
uv sync                 # install
uv run pytest           # tests
uv run ruff check .     # lint
uv run ruff format .    # format
```

## Conventions

- Python 3.10+, `src/` layout, type hints on all public functions, docstrings with a short runnable example.
- Pure functions on validated tables where possible. Validate the canonical tables on input and fail with a clear message.
- Use `logging`, never `print`, in library code.
- No network calls at import time or in constructors. Downloads (UniProt, annotation releases) are explicit, cached, and pinned to a release that is recorded.
- Random operations take a seed argument.
- Build external commands as argument lists. Never use `shell=True`.
- No mutable default arguments. No duplicated data dictionaries: enzyme rules, panels, and annotations live in data files under version control.
- Data files (enzyme registry, panels, annotation releases) are YAML, CSV, or Parquet with a schema, never hardcoded in Python.

## Scientific rules (non-negotiable)

- **UniProt accession is the key.** Gene symbols are display only. Every record has a species field.
- **Mass and m/z:** residue masses plus one water, protons for charge (`m/z = (M + z * 1.007276) / z`). Cross-check against pyteomics in tests.
- **I and L are isobaric.** Mapping treats them as equivalent and reports when it matters.
- **Not tested is not negative. Not detected is not absent.** Keep these distinct in data and figures. Absence calls should consider whether the protein was detectable.
- **Never describe a score as absolute purity.** Call it an enrichment index relative to the panel, and report a per-class breakdown with uncertainty.
- **Every score and figure records versions:** package, annotation release, panel, UniProt release, engine. See the provenance sidecar in the spec.
- **Do not claim FDR control without validation.** Dual-enzyme statistics need entrapment and simulation tests before any claim.
- **Do not use studies in annotation building for validating scores.** Keep benchmark studies held out.
- **Compartment assignments are fractional** (corona, membrane-associated, luminal, unassigned; summing to 1). Support compartment-exclusive filtering with a user-set threshold.
- **Culture medium is declared at project setup** and sets the contamination QC reference. Never guess it.
- **Block figures:** one block per annotated domain, N-terminus left to C-terminus right. Proteins without topology are "unknown" until the user or a community layer supplies it.
- **Readers** convert engine output to the canonical tables, mostly via declarative column-mapping files with a tiny fixture and a test each. Do not let engine-specific columns leak past the reader.

## Figure rules

- Separate **geometry** (a pure function returning shapes, positions, colours, labels) from **rendering** (drawing). Test geometry without drawing.
- Every plot function returns the figure and the tidy table and statistics behind it.
- Continuous colour is reversed viridis (yellow low, purple high). Provide a diverging option for signed values and p-values. Colour limits must be settable so panels are comparable.
- Stacked figures share layout, lane order, and colour limits, and show labels and colour bars once.
- Output vector formats with editable text. Use bundled fonts. Do not hardcode platform-specific fonts.
- Every figure writes a provenance sidecar next to it.

## How to work

1. **Plan before coding.** For any non-trivial task, state the plan and the tests you will write, and wait for approval.
2. **Tests first, in small slices.** One feature, one test file, one commit. Use tiny fixtures. Keep real data out of Git unless it is small and licensed for redistribution.
3. **Ask when the spec is silent or ambiguous.** Do not invent scientific rules. Open questions are listed in `docs/SPEC.md` section 14.
4. **Keep the spec current.** If a decision changes, update `docs/SPEC.md` in the same commit.
5. **Explain in plain language** when summarising work. The primary user is a scientist, not a software engineer.
6. **Do not add dependencies casually.** Propose them first, with a licence check. Do not bundle or redistribute non-open-source tools (for example DIA-NN, ChimeraX).

## Git

- Work on feature branches off `rebuild`. Small, focused commits with clear messages.
- Never commit `__pycache__`, `dist`, `*.egg-info`, large data, or secrets.
- Do not rewrite history on shared branches.

## Out of scope for v1

Writing a search engine, a desktop GUI, 3D rendering, and non-human annotations. Do not start these without a spec change.
