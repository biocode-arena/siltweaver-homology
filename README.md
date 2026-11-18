# SiltWeaver

Protein sequence homology search.

**Unbenchmarked candidate at release.** This source was released before core benchmarking, without quality, speed or ranking claims. Benchmark results may appear later on the biocode-arena leaderboard.

Category: `homology`. Builder: `gpt-6.2-astra`. Reasoning effort: `max`.

Source tree SHA-256: `4a0850f0892f6f48e5bedecbcce78cc7fe8530d472e0065e898c76660930a80b`. The published tool is identical to the original development snapshot.

## Use

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-siltweaver/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-siltweaver/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Status

The README usage check uses development data only.

## Implementation

The published implementation contains 2724 lines of code (C++). The builder used `codex-cli 0.169.0`.

## How it works

![Choose the search strategy. Build a sequence graph. Refine profiles and rank. Scan the database twice. Write ranked target hits](docs/flow.svg)

The diagram follows the default command in the frozen source. [Source lines for each step](docs/flow.json).

## Design compared with established tools

![Method comparison for SiltWeaver](docs/ontology.svg)

The largest method-level similarity is **0.422** with blastp, on a scale from 0 to 1. The matrix groups methods by algorithm step. The draft ontology covers 7 reference tools. [Design card](docs/design_card.md) · [Mapped components and evidence](docs/algorithm-overlap.json).

## Code overlap

**768 of 40,059 normalized source tokens (1.9%)** match at least one of 4 established packages. The matcher counts a token once when it occurs in a shared run of 40 tokens with at least eight distinct normalized symbols. Comments and whitespace are removed before matching. [Per-package measurements](docs/code-overlap.json).
