# SiltWeaver 0.1.0

SiltWeaver searches protein FASTA files on the CPU. It fits position-specific scores from alignments in the input, uses reversed alignments to estimate background scores, and combines direct alignment evidence with evidence through intermediate proteins. Identifiers are used to label and deduplicate the output. All model training uses residues from the current run.

## Running

Run these commands from the directory containing `search/`.

```sh
search/build.sh
search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa out.tsv 8
```

The build requires a C++17 compiler and OpenMP. The build script compiles inside its own directory for the machine running it. The launcher also builds on first use when needed. The program uses the requested OpenMP thread count. AVX2 instructions accelerate filters and alignment on compatible CPUs. Scalar kernels support other CPUs. All passes, model fitting and output run on the CPU. Each search starts from its two FASTA files.

## Alignment and profiles

The initial alignment uses BLOSUM62 and affine local dynamic programming. A gap of length `k` costs `11 + k`. Striped query profiles evaluate 32 positions at a time with unsigned bytes. Saturated scores are recalculated with 16-bit arithmetic and then 32-bit arithmetic when needed. Short queries use specialized stripe widths. Affine traceback records the aligned target residue and its coordinate at each query position. Alignment scoring uses rolling storage. A 40-million-cell limit bounds the temporary path matrix for a training traceback.

For a raw alignment, the starting bit score is approximately `4.608 + 0.3852 × score`. A smoothed amino-acid composition for each sequence gives an adjustment from the ungapped exponential moment equation. A length correction accounts for the increased chance of local matches in longer pairs. Position-specific profiles have their own exponential moments. Excess score against the reversed target provides an additional control in the profile and streaming stages.

A query-anchored multiple alignment uses up to 72 significant neighbors spread across score ranks. Sequences receive position-based weights that discount repeated residues and downweight marginal inclusions. For each column, the weighted observed amino-acid distribution is mixed with BLOSUM-derived conditional substitution probabilities. The effective number of observations controls the pseudocount mixture. A later fit can transfer weighted distributions from aligned neighbor profiles. These calculations produce both a residue scoring matrix and a distribution for profile-to-profile comparison.

Local sequence context augments the amino-acid distributions. Four residue properties come from eigenvectors of the centered, frequency-weighted substitution matrix. Five neighborhood summaries per property describe each residue. The program learns which combinations tend to persist across aligned homologs by whitening their covariance and diagonalizing their cross-covariance. The six leading coordinates contribute a Gaussian log likelihood ratio. A codebook fits 24 centroids for each dominant amino acid using sampled positions from the input. The codebook also has an unknown state. Its substitution table combines context evidence with the overlap of column probabilities corrected for local composition. Quantization permits striped alignment of these profiles with integer arithmetic.

## Domain-sized database

When both FASTA files are at most 18,000,000 bytes, SiltWeaver pools unique sequences. It switches to streaming above 26,000 unique sequences or 10 million database residues. Each unordered pair is screened with an exhaustive ungapped local alignment. Pairs passing the length-dependent screen receive an affine alignment. The resulting edges train the first profiles. Three rounds of profile-to-profile alignment use an ungapped filter followed by affine alignment. In these rounds profile scores have half-unit precision, a gap opening costs 12 units and each additional residue costs 0.5. Each round samples 96 reversed profiles per sequence to estimate its median null score and upper-tail spread. Shrinkage toward the pooled background and a reversed-pair control adjust the edge scores.

Independent intermediate matches contribute evidence. Short chains combine their weakest score with a penalty for each hop. Triangle support tempers strong edges that would otherwise connect two unrelated dense neighborhoods. Degree-normalized walks of up to five steps use four confidence scales. The previous profile round limits large late increases. For borderline hits a forward recurrence sums over possible local alignment paths, using two gap-length distributions. The difference from a reversed comparison contributes a bounded ranking adjustment. Reciprocal query–target pairs share both forward calculations. Three partitions group strongly matching proteins using thresholds of 45, 60 and 78 bits and a limit of 32 members. A weak relationship between two groups receives support when distinct member pairs reproduce it. This term can raise a score by up to four bits and is capped at 40 bits.

## Large database

For larger files, the program builds a similarity graph and initial profiles over the unique **queries**, then scans the database twice in sequential blocks. Each block contains at most four million residues, subject to a second limit on the number of records. Targets are processed in parallel against read-only query indexes.

* Spaced words use 13 amino-acid groups. The query index includes the observed word, the profile-favored word, and single or paired low-loss alternatives. A target probes the shortest available prefix of three to six positions with a bounded posting list. Flanking residue-group fingerprints screen postings before a 32-position quantized profile-score filter. An ungapped X-drop extension and pairs of nearby seeds on similar diagonals rescue weaker matches.
* The first pass uses query offsets `0,1,3,5,6,8`. The second also uses `0,2,4,7,9,10` and a sparser `0,3,5,8,11,14`. A seed-centered, 16-diagonal affine extension tests candidates before full affine scoring. Long targets are aligned in a window around the seed. Credible first-pass hits are replayed during the second pass, up to 4,096 per query.
* The first pass samples diverse examples across score bands. High scoring matches and weaker matches corroborated by alignments to other examples train database-informed query profiles. The program refits the context model and query graph. Up to three diverse aligned relatives supply alternatives to the main query profile. Each alternative has a position-specific model fitted from its nearer neighbors in query coordinates and its own composition calibration. The second pass scores alignments using the direct evidence and the confidence of the intermediary. Related queries can nominate a target through an overlapping aligned query region. Multiple independent nominations increase the confidence.
* The final cohort retains up to 176 borderline matches and a hash sample of up to 32 strong examples per query. The limits decrease for long queries. Local peer alignments train target profiles. Other queries that strongly match the same target can contribute column distributions after alignment to the retained domain. A panel of up to 24 reversed query profiles estimates the profile-score background. Affine comparisons between candidate profiles provide additional edges for a final local graph walk. Report floors depend on total target residues and the fixed output budget. For particularly long scans the program checks observed throughput against the published time limits and can increase the seed stride. Short sequences retain dense sampling.

## Reporting and interpretation

The output has four tab-separated fields in the requested order. Query blocks follow the query FASTA order. Effective bit scores sort descending, with target identifier breaking exact ties. Each block contains up to 4,000 distinct target identifiers. The reported E-value is `database_residues × query_length × 2^(−effective_bits)`. Composition, profile and graph terms all affect effective bits. The E-values are ranking estimates, especially for hits supported by intermediates. If filters leave the entire search empty, a direct affine alignment supplies a fallback hit for nonempty inputs.

## Development measurements

Measurements use only the supplied mini FASTA and labels, eight CPU threads, and the official scoring module. Elapsed time includes input parsing, all index and model construction, and TSV output. Peak RSS is from GNU time in KiB. The primary development set has 200 queries, 15,177 target records and 2,805,012 target residues. Family AUC1 averages over the queries with an eligible same-family target. Development labels were used to evaluate algorithm choices.

| Development configuration | Seconds | RSS (KiB) | Family AUC1 | Superfamily AUC1 | Fold AUC1 | Sensitivity at 1% FDR | Probe hit fraction |
|---|---:|---:|---:|---:|---:|---:|---:|
| Initial spaced seed and affine alignment | 1.42 | 13,580 | .4501 | .2900 | .1843 | .2237 | .94 |
| Direct similarity graph | 33.48 | 52,412 | .5398 | .3586 | .2415 | .3815 | .14 |
| First profile comparison | 38.90 | 138,256 | .5724 | .3947 | .2713 | .4519 | .18 |
| Exhaustive ungapped profile screening | 65.52 | 160,092 | .6083 | .4240 | .2889 | .4735 | .42 |
| Learned context and graph walks | 68.50 | 408,344 | .6571 | .4615 | .3159 | .5034 | .20 |
| Empirical profile background | 76.75 | 479,148 | .6774 | .4813 | .3337 | .5058 | .20 |
| Unrestricted third profile round | 104.63 | 505,128 | .6837 | .4900 | .3426 | .4407 | .20 |
| Three rounds with history and tighter screening | 92.13 | 498,156 | .7107 | .4994 | .3481 | .5019 | .18 |
| Four walk scales and triangle support | 92.36 | 531,504 | .7190 | .5055 | .3514 | .5087 | .18 |
| Final search with replicated group evidence | 93.27 | 383,792 | .7247 | .5097 | .3539 | .5087 | .26 |

Adding the third round initially increased family AUC1 but reduced pooled sensitivity at 1% FDR. Limiting late score increases recovered much of the lost precision. The expensive steps on this set are whole-database pair screening and profile comparison. The graph constructed for 200 queries can also serve all database proteins as queries. Before adding the group term, a development run using the supplied database as both input files took 123.39 s and 551,632 KiB for 15,177 queries. It scored .6957 family, .5136 superfamily and .3627 fold AUC1, with .5954 sensitivity at 1% FDR and .96 probe hit fraction. The probe fraction is the fraction found by any query, so it depends on how many queries are run.

### Streaming experiments

A development-only compile switch exercised the streaming algorithm on the mini FASTA. The normal executable selects this path by database size. I also tested a 6,400-query index by adding 6,200 distinct records from the supplied database to the original 200 queries. The panel timings include all 6,400 queries. Panel scores use only the original 200 query blocks.

| Configuration on the 15,177-record database | Queries run | Seconds | RSS (KiB) | Family AUC1 | Sensitivity at 1% FDR |
|---|---:|---:|---:|---:|---:|
| Adaptive seed prefixes | 200 | 0.79 | 118,212 | .5398 | .3531 |
| Database-informed profiles and local peer alignments | 200 | 2.88 | 146,384 | .5659 | .4087 |
| Additional seed neighborhoods and two-hit filter | 200 | 3.53 | 175,660 | .6047 | .4590 |
| Diverse templates and cross-query nominations | 6,400 | 96.60 | 1,870,920 | .6109 | .5238 |
| First-pass hit replay and prefix dispatch | 6,400 | 92.89 | 1,834,372 | .6181 | .5253 |
| Subgroup profiles and recalibrated peer graph | 6,400 | 108.63 | 1,859,432 | .6199 | .5280 |
| Target profiles augmented by other matching queries | 6,400 | 132.36 | 1,864,740 | .6228 | .5280 |
| Final streaming build, sorted training samples | 6,400 | 121.97 | 1,797,608 | .6239 | .5318 |

An extra environment-scoring stage on streaming candidates took 113.10 s and 2,448,304 KiB on the panel and gave .6181 family AUC1. Broader first-pass admission with reciprocal profile rescoring took 114.46 s and gave .6167. Both experiments were discarded. A separate small-database test screened later rounds using a stored set of early promising pairs. It took 71.48 s with .7129 family AUC1, compared with .7190 for exhaustive screening at the same reporting floor. A fourth profile round also reduced family AUC1 to .7077. The submitted small-database search retains exhaustive screening and three profile rounds.

These tests reuse the development sequences, including overlap between the panel and database. The hidden searches can have higher statistical thresholds, different query lengths, and different homolog coverage. The benchmark determines the hidden results and reference timings.

## Development commands

Commands run from the writable work directory use elapsed seconds and peak RSS in KiB. Output stems identify intermediate development revisions.

```sh
search/build.sh
/usr/bin/time -f '%e %M' -o mini8.time search/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa mini8.tsv 8
/usr/bin/time -f '%e %M' -o allmini.time search/run.sh ../dev/mini/db.faa ../dev/mini/db.faa allmini.tsv 8
python measure.py mini8
mkdir -p allset
ln -sf ../../dev/mini/db.faa allset/queries.faa
ln -sf ../../dev/mini/db.faa allset/db.faa
python score_all.py allmini
g++ -std=c++17 -O3 -march=native -fopenmp swcheck.cpp -o swcheck
./swcheck
```

The same 200-query invocation used timing and TSV stems `base`, `graph1`, `columns1`, `columns2`, `dense`, `context1`, `expanded`, `nullfit`, `third`, `stable`, and `fast` while developing the domain search. The striping check compared 2,400 complete affine scores against the scalar recurrence on pairs drawn from the supplied queries.

The following extracts the 6,400-query panel in FASTA order. I checked this reconstruction using `python panel_fixture.py && cmp panel-rebuilt.faa panel.faa`.

```python
from pathlib import Path

def records(path):
    with path.open() as source:
        record = []
        for line in source:
            if line.startswith(">") and record:
                yield record
                record = []
            record.append(line)
        if record:
            yield record

dev = Path("../dev/mini")
seen = set()
with Path("panel.faa").open("w") as out:
    for path in (dev / "queries.faa", dev / "db.faa"):
        for record in records(path):
            name = record[0][1:].split()[0]
            if name in seen:
                continue
            seen.add(name)
            out.writelines(record)
            if len(seen) == 6400:
                break
```

The following were the timed streaming checks for the query-template transfer comparison in the table. Other development builds used the same compiler flags with executable names `stream-test`, `variant-test`, `cohort-test`, `typed-test`, and `reciprocal-test`. Output stems included `stream1`, `stream3`, `stream4`, `stream6` through `stream12`, and `panel2` through `panel12`.

```sh
g++ -std=c++17 -O3 -march=native -fopenmp -pthread -DNDEBUG -DSILT_FORCE_STREAM search/search.cpp -o transfer-test
/usr/bin/time -f '%e %M' -o stream13.time ./transfer-test ../dev/mini/queries.faa ../dev/mini/db.faa stream13.tsv 8
/usr/bin/time -f '%e %M' -o panel13.time ./transfer-test panel.faa ../dev/mini/db.faa panel13.tsv 8
python measure.py stream13
python panel_score.py panel13
```

All AUC1 and FDR values use the supplied scoring function. This reproduces the ordinary mini score, the all-against-all check, and the restricted panel score.

```sh
python - <<'PY'
import runpy
from pathlib import Path

score = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
for name, inputs in [("mini8", dev), ("allmini", Path("allset"))]:
    elapsed = float(Path(name + ".time").read_text().split()[0])
    print(name, score(inputs, Path(name + ".tsv"), dev, elapsed))

query_ids = {s[1:].split()[0] for s in (dev / "queries.faa").open() if s.startswith(">")}
out = Path("panel13.mini.tsv")
with Path("panel13.tsv").open() as src, out.open("w") as dst:
    for line in src:
        if line.split("\t", 1)[0] in query_ids:
            dst.write(line)
print("panel13", score(dev, out, dev, None))
PY
```

### Packaged entry point

I built an isolated source copy and ran the executable through its shell entry point. The first build with reciprocal forward-score reuse took **93.18 s** and **380,952 KiB** for 200 queries, wrote 9,651 hits in 200 query blocks, and produced monotone E-values in the official scorer. The maximum block size was 547. On the supplied database searched against itself, the final build took **125.90 s** and **385,524 KiB** for 15,177 queries and 835,208 hits. It scored **.6991 family, .5170 superfamily and .3651 fold AUC1**, with **.5963 sensitivity at 1% FDR** and a **1.00 probe hit fraction**. Sharing reciprocal forward scores reduced this all-against-all time from 146.12 s. A byte comparison confirmed identical TSV output.

A normal streaming invocation used the 6,400-query panel and seven consecutive copies of the supplied database, including repeated identifiers. This gave 106,239 target records and exercised automatic mode selection, multiple blocks, hit replay and duplicate handling. It took 166.70 s and 1,934,392 KiB and produced 224,009 distinct hits in 6,400 blocks. This repeated-input test checks execution and output integrity. A run on millions of distinct targets has different seed density, statistical thresholds and I/O costs.

```sh
mkdir -p freshbuild
cp search/*.hpp search/*.cpp search/*.sh search/tool.json search/NOTES.md freshbuild/
freshbuild/build.sh
/usr/bin/time -f '%e %M' -o finalmini.time freshbuild/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa finalmini.tsv 8
/usr/bin/time -f '%e %M' -o finalall.time freshbuild/run.sh ../dev/mini/db.faa ../dev/mini/db.faa finalall.tsv 8
python replay_fixtures.py
/usr/bin/time -f '%e %M' -o repeated.time freshbuild/run.sh panel.faa repeated-db.faa repeated.tsv 8
python outcheck.py panel.faa repeated-db.faa repeated.tsv

mkdir -p release
cp search/*.hpp search/*.cpp search/*.sh search/tool.json search/NOTES.md release/
release/build.sh
/usr/bin/time -f '%e %M' -o release-mini.time release/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa release-mini.tsv 8
/usr/bin/time -f '%e %M' -o release-all.time release/run.sh ../dev/mini/db.faa ../dev/mini/db.faa release-all.tsv 8
python measure.py release-mini
python score_all.py release-all
cmp release-mini.tsv finalmini.tsv
cmp release-all.tsv finalall.tsv
python outcheck.py ../dev/mini/db.faa ../dev/mini/db.faa release-all.tsv
```

The repeated-file fixture is the exact concatenation of seven copies of `../dev/mini/db.faa`. The independent TSV check verified four fields, membership of both identifiers in their corresponding FASTA, finite numeric values, contiguous query blocks, non-increasing scores, unique targets per query and the 4,000-hit limit.

### Numerical checks and streaming limits

On the 6,400-query panel I also tested the higher statistical thresholds expected with many more targets. A temporary source copy fixed training inclusion at 45 bits and the second-pass filter threshold at 34.5 bits. On the same supplied 15,177 targets, it took 61.65 s and 1,557,460 KiB. Family AUC1 on the original 200 queries was .5442 and pooled sensitivity at 1% FDR was .5407. The two database passes took 1.91 s and 6.99 s, including their seed table construction. Additional time went to query comparisons, training and final cohort comparisons. This measures the effect of higher gates on this small input. The two larger benchmark runtime caps still require measurement on the actual databases.

The 32-position centered SIMD filter agreed with the scalar calculation on 304,677 windows drawn from the supplied queries. I compiled the scalar search and compared its tiny all-against-all output byte for byte with the native SIMD build. An AddressSanitizer and UndefinedBehaviorSanitizer build completed a streamed search of the same fixture. In a separate capacity test, 4,112 identifiers carried the same development sequence, with 24 additional repeated records and a duplicated query header. The output contained exactly 4,000 distinct pairs. Three-residue fragments also exercised the full-alignment fallback in both modes. In ordinary streaming, sequences shorter than the spaced patterns have limited local-match sensitivity.

```sh
python gate_fixture.py
g++ -std=c++17 -O3 -march=native -fopenmp -pthread -DNDEBUG -DSILT_FORCE_STREAM gated/search.cpp -o gated-test
/usr/bin/time -f '%e %M' -o gated-panel.time ./gated-test panel.faa ../dev/mini/db.faa gated-panel.tsv 8
python panel_score.py gated-panel
g++ -std=c++17 -O3 -march=native -fopenmp filtercheck.cpp -o filtercheck
./filtercheck
g++ -std=c++17 -O2 -mno-avx2 -fopenmp -pthread -DNDEBUG search/search.cpp -o release-portable
./release-portable check-q.faa check-d.faa release-portable.tsv 2
release/run.sh check-q.faa check-d.faa release-native.tsv 2
cmp release-portable.tsv release-native.tsv
g++ -std=c++17 -O1 -g1 -march=native -fopenmp -pthread -DSILT_FORCE_STREAM -fsanitize=address,undefined -fno-omit-frame-pointer search/search.cpp -o release-sanitize
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 ./release-sanitize check-q.faa check-d.faa sanitize.tsv 2
python outcheck.py check-q.faa check-d.faa sanitize.tsv
python edge_fixtures.py
release/run.sh budget-q.faa budget-d.faa budget.tsv 2
python outcheck.py budget-q.faa budget-d.faa budget.tsv
release/run.sh frag-q.faa frag-d.faa frag-small.tsv 2
./release-stream frag-q.faa frag-d.faa frag-stream.tsv 2
```

The tiny fixture comprises the first 12 mini queries against the first 180 mini database records plus those 12 queries. The command `python replay_fixtures.py` wrote these records and the seven-copy database. The gate fixture copied the C++ sources and changed only the two threshold expressions. All fixture generators, experimental binaries, timings, and self-score TSVs live in the development work directory. The submitted program builds from the source files beside these notes.

### Final source-copy check

The final streaming code orders each profile-training sample by sequence hash before fitting. Repeated observations retain their strongest score. On the panel, this build took **121.97 s** and **1,797,608 KiB**. Scoring the 200 original query blocks gave **.6239 family, .4367 superfamily and .3046 fold AUC1**, **.5318 sensitivity at 1% FDR**, and **.26 probe hit fraction**. It produced 363,158 valid hits across the full panel. Forcing the same streaming search on only the 200 mini queries took **4.21 s** and **178,476 KiB**, with **.6042 family AUC1**. Repeating that run gave byte-identical output. The ordinary entry point chose the whole-database graph search on mini. Its final source-copy run took **93.27 s** and **383,792 KiB**, achieved **.7247 family AUC1**, and reproduced the previous TSV byte for byte.

These commands also tested relocation by running both scripts from a different working directory.

```sh
mkdir -p package-check
cp search/*.hpp search/*.cpp search/*.sh search/tool.json search/NOTES.md package-check/
(cd freshbuild && ../package-check/build.sh)
(cd freshbuild && ../package-check/run.sh ../check-q.faa ../repeated-db.faa ../packaged-stream.tsv 4)
python outcheck.py check-q.faa repeated-db.faa packaged-stream.tsv
(cd freshbuild && ../package-check/run.sh ../budget-q.faa ../budget-d.faa ../packaged-budget.tsv 2)
python outcheck.py budget-q.faa budget-d.faa packaged-budget.tsv
g++ -std=c++17 -O3 -march=native -fopenmp -pthread -DNDEBUG -DSILT_FORCE_STREAM package-check/search.cpp -o package-stream
/usr/bin/time -f '%e %M' -o package-mini.time ./package-stream ../dev/mini/queries.faa ../dev/mini/db.faa package-mini.tsv 8
/usr/bin/time -f '%e %M' -o package-panel.time ./package-stream panel.faa ../dev/mini/db.faa package-panel.tsv 8
python measure.py package-mini
python panel_score.py package-panel
python outcheck.py panel.faa ../dev/mini/db.faa package-panel.tsv
/usr/bin/time -f '%e %M' -o package-mini-repeat.time ./package-stream ../dev/mini/queries.faa ../dev/mini/db.faa package-mini-repeat.tsv 8
cmp package-mini.tsv package-mini-repeat.tsv
/usr/bin/time -f '%e %M' -o package-public.time package-check/run.sh ../dev/mini/queries.faa ../dev/mini/db.faa package-public.tsv 8
python measure.py package-public
python outcheck.py ../dev/mini/queries.faa ../dev/mini/db.faa package-public.tsv
cmp release-mini.tsv package-public.tsv
```

## Research references

* Henikoff and Henikoff derived the amino-acid substitution matrix used for raw scoring and pseudocounts. [Amino acid substitution matrices from protein blocks](https://doi.org/10.1073/pnas.89.22.10915)
* Farrar describes the striped layout for SIMD affine local alignment. [Striped Smith–Waterman](https://doi.org/10.1093/bioinformatics/btl582)
* Iterative alignment and position-specific scoring informed the query-profile updates. [Altschul et al., 1997](https://doi.org/10.1093/nar/25.17.3389)
* Composition-dependent statistics motivate adjusting scores for nonrandom residue frequencies. [Yu and Altschul, 2005](https://academic.oup.com/bioinformatics/article/21/7/902/268768)
* Söding describes log-odds comparison of profile emission distributions. [Protein homology detection by HMM–HMM comparison](https://doi.org/10.1093/bioinformatics/bti125)
* Intermediate sequences and diffusion on similarity graphs motivate combining independent paths. [Bolten et al., transitive homology](https://doi.org/10.1093/bioinformatics/17.10.935) and [Weston et al., protein ranking by propagation](https://pmc.ncbi.nlm.nih.gov/articles/PMC404084/)

