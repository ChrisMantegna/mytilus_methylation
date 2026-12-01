# Mussel methylation | Site-aware analysis addendum


- [ ] Recover extraction settings, M-bias, reference accession and sample key.
- [ ] Transfer and checksum 24 count files, reference FASTA/GFF, QC, scripts and historical DML table.
- [ ] Install methylKit locally; test a small subset and monitor RAM/disk before full import.

## Design contract
24 mantle libraries; six sites; four individuals per site; three sites per historical PAH category. Retain sample ID, site ID and PAH group throughout. Link a separate six-row site table containing measured concentrations, units, dates, environmental summaries and provenance. Site-level exposure replication is six, not 24. Do not fit full site fixed effects together with a site-constant PAH predictor. Site comparisons describe sampled environments, not causal exposure effects.

## Execution checklist
| Run ID | Task | Required output / stop condition | Status |
|---|---|---|---|
| 00 | Verify local files, software, sample order | Manifest, checksums, sessionInfo, sample key | Pending |
| 01 | Import counts; check coordinates, CpG context, strand merging | 24 validated samples; inspect known CpGs against reference | Pending |
| 02 | Coverage and missingness audit | Per-sample and per-site QC; filter retention table | Pending |
| 03 | Establish shared and site-balanced CpG universes | Complete 24-sample set; candidate >=3/4 per site set; missing remains NA | Pending |
| 04 | Site EDA | Global profiles, PCA, correlation, within/between site distances, feature summaries | Pending |
| 05 | Historical reproduction | Original settings, 12-DML comparison, discrepancies | Pending |
| 06 | Six-site omnibus | Categorical site count model with dispersion; test universe, effect estimates | Pending |
| 07 | Pairwise site comparisons | 15 contrasts (6 within-group, 9 across); signed effects, tested loci, multiplicity plan | Pending |
| 08 | Exposure gradient | Site-level concentration plots, site-aware estimates, leave-one-site-out sensitivity | Pending |
| 09 | Genomic context | Coordinate crosswalk, gene/transcript overlaps, flanking CpGs and sequence | Pending |
| 10 | Environmental integration | Six-site profiles, limited prespecified exploratory associations | Pending |
| 11 | Candidate evidence | Locus dossiers, stable candidates, explicit validation hypotheses | Pending |

## Decisions to record before testing
- Coverage: historical 5x; candidate 10x sensitivity. Check whether import silently drops loci below 10x; record upper cutoff and normalization choices.
- Strand handling: verify coordinate convention, CpG-only input, and whether opposite strands already merged; never merge twice.
- Representation: strict 24/24 for EDA; proposed >=3/4 at every site for site-balanced analysis; pair-specific >=3/4 for discovery. Use common universe for direct contrast comparisons.
- Models: methylKit two-group pairwise tests with dispersion assessment; alternative categorical count model (e.g. beta-binomial) for omnibus. Do not use numeric site IDs as treatment dose. Record convergence failures.
- Multiple testing: define family before analysis; genome-wide omnibus correction; planned contrast-specific q-values plus pooled across-locus/contrast adjustment if claiming discoveries across all 15. Do not assume an omnibus screen makes unadjusted follow-ups valid.
- Effect sizes: retain continuous signed percentage-point effects and uncertainty; historical 55 pp cutoff; proposed 25/40/55 pp sensitivity, q 0.01/0.05. Define numerator/reference direction.
- Exposure inference: use site-level or hierarchical approach, report small-n uncertainty; avoid treating repeated chemistry values as independent. No pooling reads as substitute for site replication.

## Candidate locus dossier (duplicate for each candidate)
| Field | Entry |
|---|---|
| Locus ID / assembly / chromosome / coordinate / strand | |
| Contrast / signed effect / q / tested universe | |
| 24 individual methylated and unmethylated counts | |
| Six site estimates, variation, missingness | |
| Consistency across contrasts and leave-one-site-out | |
| Gene ID / transcript / feature / strand / distance to TSS | |
| Exact reference sequence and flanks (e.g. ±250 bp) | |
| Neighboring CpG methylation and regional effect | |
| SNP/CpG disruption, mappability, repeats, annotation confidence | |
| Site chemistry and environmental context | |
| Supported observation vs proposed biological mechanism | |
| Validation experiment and alternative explanations | |

## Session record (duplicate each session)
Date / run ID / computing environment:

START — previous checkpoint; inputs; script/version; expected output; today's decision:

STOP — commands executed; outputs/paths; QC result; decisions and rationale; error text; unresolved questions:

RESTART — exact next command or script/chunk; prerequisites; files to open:

## Decision ledger
| Date | Run | Decision | Alternatives | Rationale | Impact / sensitivity check |
|---|---|---|---|---|---|
| | | | | | |

## Reference and limitations
methylKit guide: https://bioconductor.org/packages/release/bioc/vignettes/methylKit/inst/doc/methylKit.html

Actual sample-site mapping, concentrations, coverage files, reference accession and historical scripts have not been inspected for this addendum. Proposed cutoffs and modeling approaches are not finalized; pilot locally before full-scale execution. No data analysis has been run.
