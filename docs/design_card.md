# Design card: SiltWeaver (homology)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| mmseqs-gpu | 0.284 | 0.198 |
| diamond-ultra | 0.333 | 0.281 |
| mmseqs | 0.377 | 0.302 |
| mmseqs-s75 | 0.407 | 0.344 |
| last | 0.231 | 0.167 |
| diamond-fast | 0.336 | 0.281 |
| blastp | 0.422 | 0.365 |

blastp explains the largest share of this tool's components alone (0.365).

## Outside the library

RUS is 0.427: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 14 unmapped items as explained gives RUS 0.264; counting them as unexplained gives 0.583.

The reference tools score 0.000 to 0.312 against each other; this tool is above that range. Leave-one-out RUS of each reference, scored against the other references: mmseqs-gpu 0.083, diamond-ultra 0.000, mmseqs 0.000, mmseqs-s75 0.000, last 0.250, diamond-fast 0.000, blastp 0.312. Each reference is scored against the other 6 references and this tool against all 7, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.427, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| sequence_representation | `sequence_representation/alphabet/discretized_profile_alphabet/unlisted` | published_in_field | In the HHblits prefilter the target profiles are discretized sequences over a 219-letter alphabet, each letter one of 219 archetypical profile columns (HH-suite3 paper). The original HHblits paper was read as abstract only. | columns.hpp:30-37; columns.hpp:120-125; columns.hpp:74-81; columns.hpp:81-91; network.hpp:57-65 |
| seeding | `seeding/position_sampling/seed_position_sampling/fixed_step` | published_in_field | The LAST manuals describe lastdb -W (initial matches only at positions that are minimum in a window of consecutive positions, under the seed letter order) and -w (every n-th position), and do not limit -W to DNA. These are documented current options, not the method of the original LAST paper. | stream.hpp:318-324; stream.hpp:731-742; stream.hpp:740-742; stream.hpp:846-851 |
| gapped_alignment | `gapped_alignment/probabilistic_dp/pairwise_alignment_ensemble/unlisted` | published_in_field | LAST can score a sequence pair by a full score (sum over many alternative alignments, lastal -J 1) instead of an ordinary score from one alignment (manual), and Frith 2024 describes this probability-adding method, tests random-sequence scores for DNA and proteins, and implements it in LAST. | forward.hpp:23-35; forward.hpp:5-9; forward.hpp:24-28; forward.hpp:28-35; search.cpp:110-115 |
| scoring_system | `scoring_system/profile_scoring/position_specific_score_matrix/iterated_alignment_pssm` | published_in_field | PSI-BLAST combines significant alignments into a position-specific score matrix (abstract), Gribskov et al. introduced profile analysis (abstract), MMseqs2 and MMseqs2-GPU build and align with profiles, and CS-BLAST derives context-specific profiles from a window around each query residue (abstract). | search.cpp:40-46; search.cpp:44-49; profile.hpp:189-196; profile.hpp:231-236; profile.hpp:225-236 |
| statistics | `statistics/extreme_value_parameters/empirical_null_fit/unlisted` | published_in_field | HMMER3 fits the Gumbel location to scores of about 200 random sequences, and FASTA estimates E-values by regression on the scores of library sequences, from shuffled sequences for small libraries (guide), with the 1988 and 1998 papers (abstracts) using shuffling (RDF2) and the scores of unrelated sequences. | network.hpp:84-91; network.hpp:86-92; network.hpp:109-113; cohort.hpp:149-155; cohort.hpp:136-142; cohort.hpp:167-173 |
| search_strategy | `search_strategy/pass_structure/iterative_profile_search/unlisted` | published_in_field | PSI-BLAST, JackHMMER and HHblits iterate profile searches (abstracts), MMseqs2 iterates with profiles built from earlier results (full text), and a review covers profile-profile methods (abstract). | search.cpp:40-46; search.cpp:44-49; search.cpp:51-55; stream.hpp:672-682; stream.hpp:879-893; stream.hpp:928-932; stream.hpp:619-630 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| seeding | Target lookup tries successively longer spaced prefixes according to posting frequencies in the indexed query units and can reject an overfrequent full key. | The frequency_adaptive_seed method specifies an occurrence bound in the target database. Here query-side frequencies determine how many letters must match, so the mechanism changes seed acceptance but does not satisfy that condition literally. |
| seeding | First-pass target coordinates can be replayed as verified anchors on the second scan. | No seeding method covers reuse of a prior alignment position that can independently admit a candidate. |
| seeding | An exact whole-sequence lookup can independently anchor a short streamed target. | The exact key spans the entire target at its actual length, while contiguous_exact_word specifies a fixed word length. |
| prefilter | Two weak hits can support an anchor when their separation falls in a window and their query and target advances differ by an allowed amount. | The two-hit method requires equal diagonals. This rule explicitly admits diagonal displacement and allows sufficiently strong single hits. |
| prefilter | A conditional affine-gap corridor score verifies streamed anchors before final local alignment. | The corridor is a gapped filter for seeded candidates. The banded_local_dp node describes final alignment, and the prefilter slot has no method for this corridor test. |
| prefilter | For a long target, the anchor coordinates select a target interval within which the final alignment is computed. | No prefilter method describes restricting target coordinates to an anchor-centered interval. A target interval and a diagonal band impose different restrictions on alignment cells. |
| prefilter | An alignment between two queries can transfer one query's target anchor to the other query and trigger a fresh target-window alignment. | No candidate filter covers transitive proposal of a target position through a third sequence. |
| scoring_system | A state-pair score combines profile emission overlap with a fitted context log-odds term and rescales the odds across column centers. | The table scores pairs of discrete profile states using a covariance-based fit. The learned residue-similarity method specifies network embeddings, and a residue PSSM scores a query position against a residue. |
| scoring_system | Penalized bottleneck paths and degree-normalized walks at several scales propagate indirect alignment evidence into graph ranks. | No scoring method covers ranking a pair by paths or walks through other sequence nodes. |
| scoring_system | Replicated links between groups of nodes can raise a pair's final graph score. | No scoring method combines repeated intergroup links. The groups contribute ranking evidence without a representative-first database search. |
| scoring_system | Streamed comparisons combine base and enriched-profile scores, admit confidence-weighted variant-profile scores, and can receive votes through aligned query neighbors. | The PSSM node covers the underlying profile scores. No method covers combining those scores with variant confidence or votes through other queries. |
| scoring_system | A high score against the reversed orientation of the particular target can reduce its forward ranking score. | This pair-specific control modifies the rank separately from fitting the distribution of control scores, and no scoring method describes the penalty. |
| statistics | The raw-score conversion subtracts a log-length term, and the reported E-value multiplies the full search space by two raised to minus the final ranking score, including graph-supported increments. | No method describes this conversion of the composite score. Sequence lengths are not reduced by an expected alignment length, and the output includes an E-value. |
| search_strategy | Streaming can collect near-hit and strong target regions after initial alignment, build peer profiles within that cohort, transfer column evidence through shared targets, and rerank the cohort. | The iterative profile node covers refitting profiles, but no strategy describes this target-cohort reranking step. Its selection follows an initial gapped alignment. |

No absent slots.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 258 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ab7e79d3de0d.
- Reference library: homology_sota_v1 (mmseqs-gpu, diamond-ultra, mmseqs, mmseqs-s75, last, diamond-fast, blastp).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
