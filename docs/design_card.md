# Design card: reedgene (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.578 | 0.639 |
| pyrodigal-meta | 0.526 | 0.556 |
| pyrodigal | 0.452 | 0.611 |
| fraggenescan | 0.394 | 0.389 |
| prodigal | 0.452 | 0.611 |
| phanotate | 0.286 | 0.333 |
| glimmer3 | 0.286 | 0.250 |
| balrog | 0.261 | 0.333 |

metagenemark2 explains the largest share of this tool's components alone (0.639).

## Outside the library

RUS is 0.222: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 1 unmapped item as explained gives RUS 0.208; counting it as unexplained gives 0.250.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.222, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| model_training | `model_training/self_training_on_input/cluster_then_retrain/unlisted` | published_in_field | Glimmer-MG groups metagenomic sequences by likely source organism and retrains its models within each cluster, as is done in iterative schemes for whole genomes. | src/gfind.cpp:308-311; src/gfind.cpp:331-344; src/gfind.cpp:367-370; src/gfind.cpp:416-416; src/gfind.cpp:310-311 |
| gene_selection | `gene_selection/local_selection/greedy_overlap_resolution/maximum_overlap_greedy` | published_in_field | Glimmer2 resolves overlaps with rules on ORF lengths, scores and the IMM score of the overlap (as quoted in the Glimmer3 paper), and Orphelia selects genes greedily with a maximal overlap of 60 bp. | src/gfind.cpp:183-184; src/gfind.cpp:192-201; src/gfind.cpp:199-199; src/gfind.cpp:200-200; src/gfind.cpp:184-184 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | Input-derived seed genes are selected by sense-base count plus fixed start-type weights or an edge-partial penalty, with greedy overlap tolerance and a lower score cutoff when the initial seed set supplies little data. | no family/method fits: the self_training_on_input family fits, but its nearest method, long_orf_training_set, requires non-overlapping long ORFs, whereas these seeds permit overlap and are selected by a length-plus-start score. Its length_only variant also excludes the start-type and partial penalties, and composition_filtered requires absent amino-acid profile screening. No GC-frame bootstrap, GC-derived heuristic seed model or homology-selected seed method applies; unlisted cannot relax a method-level mismatch. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 134 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
