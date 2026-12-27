# Experimental design for building and validating Pytato

**EV proteomics: dual-enzyme coverage, surface shaving, purity gradients, and immunocapture**

*Draft v0.2 · 2026-12-26 · Companion to docs/SPEC.md · All run counts and parameters are proposals for discussion*

## 1. Background and purpose

Pytato is a Python package for extracellular vesicle (EV) proteomics. Its main functions are publication-ready figures, EV compartment annotation and purity scoring, and dual-enzyme mapping (comparing peptides from two enzymes digested from the same protein). The experiments below are intended to (1) build the first compartment annotations, (2) benchmark the purity score against known gradients, (3) test the dual-enzyme statistics, and (4) check contamination QC in both benchmark contexts: plasma EVs and cell-culture conditioned media (CM).

Wet-lab parameters (concentrations, times, buffers) are left to the lab and listed as decisions in section 12. Run counts are illustrative and meant to be revised.

| Experiment | Question | Context | Role | Approx. DIA runs |
|---|---|---|---|---|
| **E0** Digestion and workflow pilot | Which thermolysin conditions digest best? Do the beads tolerate them? Does CaCl₂ elution work? | Pooled lysate | Method optimisation; locks protocols for E1 to E5 | about 30 |
| **E1** Paired dual-enzyme | How much does thermolysin add to trypsin, per protein and per domain? Can peptide-level differences between groups be shown? | Plasma, 10 donors (5 cancer, 5 non-cancer) | Dual-enzyme method development, figures, and a peptide-level demonstration | 20 |
| **E2** Surface shaving | Which proteins and domains are surface-exposed or protected? | Plasma and CM | Annotation building | 24 per context |
| **E3** Plasma purity gradient | Does the purity index rank preparations sensibly? | Plasma | Benchmark | 180 |
| **E4** CM purity gradient | Same question in cell media | CM | Benchmark | 30 |
| **E5** Tetraspanin immunocapture | What travels with CD9, CD63, or CD81 positive EVs? | CM (plasma optional) | Independent reference evidence | 15 |
| **Total** |   |   |   | about 320, plus QC injections and blanks |

## 2. Principles that apply to every experiment

- **Two roles, kept separate.** Samples used to build annotations (E2, E5) and samples used to benchmark the purity score (E3, E4) come from different biological preps (different donors, pools, or culture batches). This held-out rule cannot be added after the data are collected.
- **Split before treatment.** Arms that will be compared start from the same material and the same protein amount.
- **Optimal digestion takes priority over the enrichment method for each enzyme.** Within a comparison, enrichment and lysis are done once, then the lysate is split and each enzyme arm is digested with its own optimised protocol (for example thermolysin at higher temperature on a heat-tolerant cleanup bead). Across conditions in a gradient, enrichment is the variable under test, and every condition is lysed and then digested with the same fixed, optimised protocol for each enzyme.
- **Randomised, interleaved run order,** with a pooled QC sample injected at regular intervals.
- **Blanks and controls in every batch** (section 9).
- **Pre-registered success metrics.** Expected outcomes and pass/fail thresholds are written down before acquisition (section 10). Benchmark data are not used to tune the method.
- **Independent measurements alongside proteomics** where possible (particle counts, ApoB, Western blot or flow), so the purity score is validated against something other than itself.
- **Search databases include the known background:** the human reference proteome, the bovine proteome for EV-depleted FBS cultures, antibody and bead sequences for immunocapture, enzyme sequences, and common contaminants. The culture medium type is recorded for every CM sample.
- **Two searches per dual-enzyme dataset on the same raw data:** a full-database search, and a gated search in which the second-enzyme search is restricted to proteins confident from the first. An entrapment database is added to measure false discoveries.
- **Metadata for every run:** sample ID, enzyme, biological sample, acquisition mode, context, isolation method, culture medium, and viability (for CM).

## 3. E0: Digestion and workflow pilot

For the thermolysin arm, optimal digestion matters more than the enrichment method. The digestion protocol is therefore optimised and fixed before E1 to E5. E0 also settles the bead and elution questions.

### Digestion optimisation

- Use a common pooled lysate (for example pooled Mag-Net lysates, or a more plentiful EV material), split across conditions, so differences come from digestion and not from the sample.
- **Starting point: the current conditions.** Thermolysin for 30 minutes to 1 hour at an enzyme-to-protein ratio of 1:500 to 1:2000, already tuned for longer peptides using gels, BCA, and cell lysates (temperature to be recorded). Vary time, ratio, temperature, and Ca²⁺ concentration (mM range) in a small fractional design around that region.
- **The goal is limited, reproducible digestion, not complete digestion.** The target is a peptide length distribution that fits the DIA search window, with high identifications and good reproducibility between replicates.
- **Verify in the real matrix.** Conditions tuned on cell lysate must be rechecked on Mag-Net plasma lysates and on EV lysates from cell media, which are low-input and membrane-rich. At low input, a ratio of 1:500 to 1:2000 means nanogram amounts of enzyme, so also check pipetting accuracy and autolysis background.
- **Control the timing.** Limited digestion is sensitive to kinetics, so time every sample identically and quench consistently (for example by chelating Ca²⁺ or acidifying).
- Include a trypsin reference arm at its standard conditions.
- Readouts: identifications, missed-cleavage rate, observed cleavage specificity against the configured rule, peptide length distribution, reproducibility between replicates, and autolysis peptides from enzyme-only blanks. Gels and BCA remain useful bulk checks, but a gel shows loss of intact protein and not peptide quality, and BCA responds differently to peptides of different lengths, so the MS readouts decide.
- **Search implications.** Longer, partially digested peptides mean many missed cleavages and some semi-specific cleavage. Check each search engine’s maximum missed-cleavage setting, and compare a predicted library with an empirical library built from DDA runs.
- Check that the chosen cleanup (heat-tolerant bead PAC or SP3, S-Trap, or similar) is compatible with each digestion condition.

### Workflow questions settled in the same pilot

- **Bead heat tolerance.** Test the Mag-Net beads directly (binding capacity, and leachables in a blank run). If they cannot take the temperature, lyse on the SAX beads and transfer the lysate to a heat-tolerant bead for cleanup and digestion.
- **Elution of intact EVs** (needed for the combined Mag-Net plus UC or SEC arms and for characterisation): 1 M NaCl versus CaCl₂ at matched ionic strength (about 0.33 M) and matched chloride (about 0.5 M), judged by particle yield, size and aggregation (NTA or DLS), tetraspanin recovery, proteome depth, and a protease-protection integrity check. CaCl₂ is not needed at molar levels for digestion, since mM Ca²⁺ can be added afterwards.

**Runs:** about 30, to be designed. The chosen protocol is then locked and recorded in the sample metadata.

## 4. E1: Paired dual-enzyme experiment

Ten plasma donors (5 cancer, 5 non-cancer), each processed with Mag-Net (5 washes). For each donor, two isolations (100 µL plasma each) are lysed and combined, then split into two arms: trypsin and thermolysin, each digested with its optimised protocol from E0. Both arms share the same lysate and protein amount. Total: 20 DIA runs.

### What it supports

- Paired coverage statistics per protein and per domain, feeding the block figures, sequence maps, and composition bars.
- Enzyme concordance of the purity composition between the two digests of the same sample.
- Digestion QC: cleavage-site logos and missed-cleavage rates, especially for thermolysin.
- Tests of the gated-search and prior-based dual-enzyme statistics on real data.
- A demonstration of peptide-level questions, for example peptides detected in one group and not the other, using detectability-aware absence calls.

### What it does not support

- Annotation building (no shaving or washes in this design).
- Purity benchmarking (no purity gradient and no held-out split).

### Caution on ground truth

Neither enzyme arm is truth. A protein seen with only one enzyme may be a false positive or a real detection that the other enzyme missed. False discovery is measured with an entrapment database on these same runs, and optionally with a known-composition spike-in.

### Design points

- **Donors.** Five cancer and five non-cancer, matched as far as possible on age, sex, and collection and processing details, with a haemolysis measure recorded and consent confirmed for this use. The group comparison is a demonstration (for example an epitope-bearing peptide detected only in one group), not a biomarker claim. Donors are plentiful, so more biological replicates are preferable to technical duplicates.
- **Controls beyond the 20 runs:** process blank, enzyme-only blank (thermolysin self-digestion peptides), and pooled QC.
- **Thermolysin spectral library.** Predicted libraries may be less reliable for non-tryptic peptides (to be verified for the software in use). Consider a few DDA runs on a pooled thermolysin digest to build an empirical library.
- **Run order** randomised, with the two arms interleaved.

## 5. E2: Surface shaving

Question: which proteins and domains are on the EV surface, and which are protected inside? The same EV prep is split before treatment into four arms.

| Arm | Treatment | Purpose |
|---|---|---|
| 1. Untreated | None | Baseline |
| 2. Proteinase K | Intact EVs | Removes exposed domains |
| 3. Proteinase K + detergent | Vesicles disrupted first | Shows what was protected by the membrane |
| 4. Mock | Incubation without active protease (for example inhibitor only) | Controls for incubation effects |

**Digests:** trypsin and thermolysin on every arm, so topology figures get dual-enzyme loop coverage. **Replicates:** 3 biological preps. **Runs:** 3 preps × 4 arms × 2 enzymes = 24 per context. A pilot with one prep is recommended first.

### Pass/fail gates (set in advance)

- Known surface proteins (for example CD9, CD63, CD81, ITGB1) lose their exposed loops after proteinase K.
- Known luminal proteins (for example TSG101, ALIX, SDCBP) survive proteinase K without detergent and are lost with detergent.
- If luminal markers are lost without detergent, the vesicles were damaged and that prep is discarded.

### Readouts

- Per-protein and per-peptide survival (proteinase K versus untreated, normalised to the mock).
- Per-domain protection, which feeds the three-block topology figure.
- Evidence entries for the annotation matrix, recorded as positive, negative, or not tested.

These preps build annotations, so the purity benchmark (E3, E4) must use different preps. A wash arm (for example salt or carbonate) can be added to the same experiment to inform corona versus peripheral membrane calls.

## 6. E3: Plasma purity gradient

The gradient combines a dose series (number of Mag-Net washes) with distinct method families, so the purity index is tested both within and across methods.

| Condition | Notes | Enzymes |
|---|---|---|
| Raw plasma | Lowest EV enrichment expected | Trypsin + thermolysin |
| SEC alone |   | Trypsin + thermolysin |
| UC, 1 spin |   | Trypsin + thermolysin |
| UC, 2 spins |   | Trypsin + thermolysin |
| Mag-Net, 1 wash | Wash series | Trypsin + thermolysin |
| Mag-Net, 3 washes | Wash series | Trypsin |
| Mag-Net, 5 washes | Method reference | Trypsin + thermolysin |
| Mag-Net, 7 washes | Wash series | Trypsin |
| Mag-Net, 10 washes | Wash series | Trypsin + thermolysin |
| Mag-Net (5 washes) + UC | Combined method | Trypsin |
| Mag-Net (5 washes) + SEC | Combined method | Trypsin |

**Runs:** 11 conditions × 10 (5 pools × technical duplicate) with trypsin = 110, plus 7 conditions × 10 with thermolysin (raw, SEC, UC×2, Mag-Net 1, 5, and 10 washes) = 70. Total 180. Using both enzymes on all conditions would be 220. The full 1 to 10 wash series would add about 50 trypsin runs. To reduce the load, thermolysin could be run as a single injection per pool (35 runs instead of 70, total 145).

- **Replicates:** five independent plasma pools, each analysed in technical duplicate (10 runs per condition and enzyme). Within a pool, all conditions are made from the same plasma, which separates method effects from donor effects. Use different donors from E2.
- **The unit of replication is the pool (n = 5), not the run (n = 10).** Technical duplicates are not independent, so statistics average them or model them as nested within pool. Pools also average over donors, which lowers donor-to-donor variability, so record how many donors go into each pool.
- **The technical duplicate is a repeat isolation** from the same pool, so it captures workflow variability as well as instrument variability.
- **Plasma budget.** One full replicate needs about 1.4 mL (placeholder volumes: Mag-Net 100 µL for each of 7 preps including the two combined arms, UC 100 µL × 2, SEC 500 µL, and a small amount for raw plasma). Duplicate isolations need about 2.8 mL, so each pool combines 3 to 5 donors: 3 if each isolation is split between enzymes after lysis, about 5 if thermolysin gets its own isolations. Pools use non-cancer donors only, to keep disease out of the method comparison.
- **Common digestion.** After isolation, every condition is lysed and digested with the same optimised protocol for each enzyme, so differences between conditions reflect enrichment and not digestion.
- **Orthogonal measures on the same aliquots:** particle counts (for example NTA) and protein per particle, an ApoB or other lipoprotein readout, and Western blot or flow for selected EV markers.
- **Do not assume a monotonic ranking.** More washes may remove loosely bound proteins and some vesicles alike, so the index could plateau or drop. That would be a finding, not a failure.

## 7. E4: Cell-media purity gradient

A parallel gradient for CM, using the same structure as E3.

| Condition | Notes |
|---|---|
| Raw CM, concentrated | Lowest EV enrichment expected |
| Mag-Net, 5 washes | Method reference. Developed for plasma, so treat as a comparison condition and not a known high-purity anchor |
| UC, 1 spin and UC, 2 spins |   |
| SEC |   |
| Differential centrifugation pellets: low, medium, and high speed | Three conditions |
| Stressed or low-viability culture (optional) | Debris and apoptotic-body-rich condition, to test that the index responds to contaminants |
| Medium-only control | Processed identically; sets the FBS or supplement baseline for contamination QC |

**Runs:** 9 conditions × 3 replicates with trypsin = 27, plus 3 medium-only controls = 30. A thermolysin subset is to be decided (section 12).

- **Culture medium.** Ideally run in both serum-free and EV-depleted FBS media. If budget is limited, run the full gradient in one medium type and a reduced set (raw, UC×2, medium-only control) in the other. The medium type is declared for each sample.
- **Ranking expectations for Mag-Net in CM are looser than for plasma.** Bead binding and wash behaviour may not carry over to the lower-protein, different-background CM.
- **Orthogonal measures** as for E3, plus culture viability for each batch.

## 8. E5: Tetraspanin immunocapture

Immunocapture with anti-CD9, anti-CD63, and anti-CD81 gives independent evidence of what travels with EVs. Arms (same pooled CM per replicate): anti-CD9, anti-CD63, anti-CD81, isotype IgG, and bead-only. With 3 replicates: 15 runs. Capture from plasma is optional.

### Interpretation

- It answers whether a protein is associated with tetraspanin-positive EVs. It does not assign a compartment: corona proteins on the vesicle surface are co-captured too. It supports the EV versus free-contaminant weights in the purity panel, while compartment calls still come from shaving and washes.
- It defines a subpopulation, since CD9-, CD63-, and CD81-positive EVs overlap only partly. Call it a “tetraspanin-captured reference”, not truth. Proteins found in all three captures are high-confidence EV-associated, and proteins found in only one point to subpopulations.
- The capture target is always enriched, so it is excluded from any scoring that uses its own capture (otherwise the check is circular).

### Requirements

- Isotype IgG and bead-only controls on the same pooled CM, so enrichment is judged against a matched background.
- Decide on elution versus on-bead digestion early. Antibody and bead peptides (IgG chains, streptavidin) will dominate on-bead digests. Add the antibody sequences to the search database so they are flagged as known background.
- Capture preps build reference profiles, so they belong to the annotation set, not the benchmark set.

## 9. Controls

| Control | What it measures | Used in |
|---|---|---|
| Process blank | Reagent and handling background | All |
| Medium-only | FBS or supplement baseline | E4, E5 |
| Enzyme-only blank | Self-digestion peptides (thermolysin, proteinase K, trypsin) | All |
| Isotype IgG and bead-only | Capture background | E5 |
| Pooled QC | Instrument stability across the run order | All |
| Spike-in standard (optional) | Known-composition check of presence calls and entrapment | E1, E3 |

## 10. Pass/fail gates and success metrics

These are to be finalised, with numeric thresholds, before any data are acquired.

- **Shaving gates:** as in section 5.
- **Plasma gradient (E3):** raw plasma ranks lowest; SEC and UC separate from raw; the lipoprotein fraction falls across the wash series; the index agrees in direction with the orthogonal measures. The relative ranking of UC and Mag-Net is not assumed in advance.
- **CM gradient (E4):** raw CM ranks lowest; the stressed culture shows a higher debris fraction; the medium-only control matches the declared contamination reference.
- **Dual-enzyme (E1):** paired coverage gain is reported with uncertainty; false discoveries are measured with entrapment; calibration plots are reported at peptide and protein level.
- **Data quality:** thresholds for identifications per run, pooled-QC variability, and blank contamination are set in advance.

## 11. Held-out split and phasing

| Dataset | Use | Prep source |
|---|---|---|
| E0 pilot | Digestion and workflow optimisation | Pooled lysate; not used for annotations or benchmark |
| E2 shaving | Build annotations | Annotation set A |
| E5 immunocapture | Reference profiles | Annotation set A |
| E3 plasma gradient | Benchmark | Benchmark set B (different donors or pools) |
| E4 CM gradient | Benchmark | Benchmark set B (different culture batches) |
| E1 paired dual-enzyme | Dual-enzyme method development and figures | Its own samples; not used for annotations or benchmark ranking |
| Existing Mag-Net vs UC vs raw data | Exploratory test of the index and small test fixtures | Existing |

**Rule:** no sample, prep, or donor appears in both the annotation set and the benchmark set.

### Suggested phasing

- **Phase A:** E0 pilot (digestion and workflow), then E1 (20 runs). This gives the earliest dataset for the dual-enzyme figures.
- **Phase B:** plasma, covering E2 (plasma) and E3. Existing Mag-Net data allow early comparison.
- **Phase C:** cell media, covering E2 (CM), E4, and E5.

## 12. Decisions needed from the lab

- E1: donor selection and matching criteria for the 5 cancer and 5 non-cancer donors, and the consent and pre-analytical details to record.
- Proteinase K amount, time, temperature, and inhibitor; detergent type and concentration; definition of the mock arm.
- Wash buffers for the Mag-Net series, and whether to add salt or carbonate wash arms to E2.
- Plasma: number of donors per pool (3 to 5, depending on whether thermolysin gets separate isolations). CM: number of replicates and what a replicate is (culture batch).
- Thermolysin spectral-library strategy (empirical DDA pool or predicted).
- Elution versus on-bead digestion for E5; antibodies and isotype controls.
- Which conditions get thermolysin in E3 and E4.
- Scope of culture media in E4 (both types or one).
- Orthogonal assays and methods (particle counts, ApoB, Western or flow).
- Whether to include a spike-in standard, and which.
- Numeric acceptance thresholds, and a sample-size justification (not computed here).
- Cleanup chemistry after lysis (PAC, SP3, or S-Trap) and the digestion conditions chosen in E0.
- Bead heat tolerance and the elution buffer (resolved in E0).

## 13. How the data feed Pytato

| Experiment | Pytato outputs |
|---|---|
| E0 | Locked digestion and elution protocols; digestion-QC test data |
| E1 | Dual-enzyme figures (block, sequence maps, composition bars), digestion QC, gated-search and prior-based statistics tests, entrapment validation |
| E2 | Annotation evidence matrix, protease-protection module, topology figures |
| E3, E4 | Purity composition validation, enzyme concordance, contamination QC, calibration |
| E5 | EV-associated reference profiles, overlap figures |
