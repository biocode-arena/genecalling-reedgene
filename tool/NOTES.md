# gfind: prokaryotic gene caller (notes)

## Layout

- `run.sh <genome.fna> <out.gff3> <threads>`: entry point. Runs `gfind` in this
  directory; if the binary is missing it runs `build.sh` first.
- `build.sh`: `g++ -O2 -std=c++17 -static` of `src/gfind.cpp` into `gfind`.
  Static linking is needed because the conda gcc links a newer libstdc++ than the
  system runtime provides (the dynamic binary failed with GLIBCXX_3.4.32 missing).
- `src/gfind.cpp`: the whole program (single file, C++17, no dependencies).
- Threads: the program is single-threaded. It takes ~1 s for a 0.7 Mb genome and
  ~3 s for 5.5 Mb, so the 8-thread cap is not a constraint. No GPU is used.

## Algorithm

All parameters are either self-trained on the input or numeric values fitted on
the five dev items (listed below). No sequence, protein or model of any other
genome is embedded.

1. **Input.** FASTA is read; the contig name is the first word of the header.
   Any character other than A/C/G/T is a hard break: no gene may contain it.

2. **Candidates.** For each strand (the reverse strand is scanned on the reverse
   complement), each reading frame, and each in-frame stop codon of the active
   stop set, the open reading frame runs from the previous in-frame stop (or the
   contig edge) to this stop. The start is the ATG/GTG/TTG in that ORF that
   maximises (sum of coding log-odds from the start to the stop) + (start log
   prior: ATG 0, GTG -1.2, TTG -1.6). If the ORF touches the contig edge with no
   start codon, the first in-frame codon is used as a partial start with penalty
   -3 nats. The candidate's 3' end is always the stop codon.

3. **Scoring.** The coding model is a 3-periodic order-k Markov chain: for each
   codon position, P(base | previous k bases). The background is a homogeneous
   order-k chain over the same contigs. A candidate's score is the sum over its
   bases of log P_coding - log P_background, in nats. Order k is chosen from the
   amount of coding sequence: k = clamp(floor(log4(codingBp/400)), 2, 5). Counts
   use pseudocount 1.

4. **Selection.** Candidates are sorted by score. A candidate is accepted if it
   overlaps at most 60 bp of already-accepted genes on the same strand and at most
   60 bp on the other strand. Candidates scoring below the threshold are dropped
   before selection (see thresholds below).

5. **Self-training.** Round 0 trains on the longest ORFs: candidates with a
   length score (bp) are selected with minimum length 600 bp (fallback 120 bp when
   the total is under 6 kb). Then 5 scan-and-select rounds, retraining on the accepted
   genes between them. Training uses the oriented CDS of each accepted gene (the
   stop codon excluded), counted by codon position.

6. **Genetic code.** Three stop sets are tried, each with the full self-training:
   {TAA,TAG,TGA} (standard, code 11), {TAA,TAG} (TGA = Trp or Gly: codes 4 and 25)
   and {TAA,TGA} (TAG read as sense: some phages). The stop set with the largest
   total score of accepted genes is kept. The TAA-only set is excluded: it reads
   through both TAG and TGA and won on noise in a 5 kb phage. On the dev set the
   total score picked the right stop set for all five items once TAA-only was
   excluded; the code-4 genome (i03) had 36 % more coding bases under {TAA,TAG}.

7. **Mixed and short contigs.** For inputs of at least 2 Mb with at least 50
   contigs, the contigs are split into four GC groups by 1-D k-means on GC (weighted
   by length). Each group gets its own model; a group with under 30 kb of accepted
   coding sequence uses the model of all contigs. Single genomes and multi-replicon
   inputs (fewer than 50 contigs) use one model. Contigs under 2.5 kb use the
   threshold +5 nats (a higher bar, because short contigs carry less evidence per
   gene).

8. **Output.** One `CDS` row per accepted gene: 1-based inclusive coordinates
   with the stop codon inside, the score as the score column, strand, phase 0,
   and `ID=cdsN` (plus `partial=true` for a partial start). Genes are ordered by
   contig and start.

## Parameters and what they were fitted on

Fitted on the dev items (`dev/mini`, self-scored with the official `score.py`):

- candidate threshold 6 nats (grid 0, 3, 5, 7, 10, 20; 3 and 0 were worse
  through false positives, 10 and up were worse through lost genes);
- overlap limits 60 bp same strand and 60 bp opposite strand (grid 0, 30, 60,
  100, 120; 0 blocked genes whose 3' ends are separated by a 3–4 bp overlap);
- the +5 nat threshold for contigs under 2.5 kb (checked on a synthetic
  300–1500 bp mix made from dev genomes; short contigs preferred 10–12 nats,
  long ones 6);
- start prior weights (only affect start placement, not the 3' end).

## Results

Dev (`dev/mini`, official `score.py`, local self-score, not a benchmark result):

| item | F1 | precision | recall | start acc |
|---|---|---|---|---|
| i01 (bacterium 0.67 Mb) | 0.974 | 0.979 | 0.968 | 0.907 |
| i02 (archaeon 0.66 Mb) | 0.993 | 0.998 | 0.988 | 0.868 |
| i03 (code 4, 0.58 Mb) | 0.969 | 0.986 | 0.952 | 0.852 |
| i04 (phage 40 kb) | 0.809 | 1.000 | 0.679 | 0.868 |
| i05 (phage 5 kb) | 0.857 | 1.000 | 0.750 | 0.833 |
| mean | 0.920 | 0.993 | 0.867 | |

Synthetic fragmented tests, built by `tools/make_mix.py` from the dev genomes
i01, i02, i04 (not hidden data; the dev truth projected onto contigs):

- 1–30 kb contigs, 1.36 Mb, 91 contigs: F1 0.952 (single model 0.951, four GC
  groups 0.948 at the time of comparison, before the length threshold).
- 300–1500 bp contigs, 1.36 Mb, 1509 contigs: F1 0.821 (threshold 6 gives 0.78,
  10 gives 0.83, 12 gives 0.81).

Speed: 0.02 s for a 40 kb phage; about 0.5 s for a 0.7 Mb genome; 2.8 s for a 5.5 Mb
multi-contig input at 8 threads (the program is single-threaded), peak RSS 26–38 MB.

## Commands run

```
cd genecaller && sh build.sh                       # build (static)
sh genecaller/build.sh                             # rebuild after edits
tools/run_dev.sh sw/<name>                         # run all five dev items into sw/<name>/
python3 -I tools/evaldev.py sw/<name> -v           # official score.py, per item
python3 -I tools/make_mix.py /tmp/synth 1000 30000 1 i01 i02 i04
python3 -I tools/make_mix.py /tmp/synth2 300 1500 2 i01 i02 i04
GF_GROUPMIN=1000 genecaller/gfind <contigs.fna> <out.gff3> 8   # force GC grouping on a small mix
GF_MODE=7 GF_DUMP=<file> GF_VERBOSE=1 genecaller/gfind ...     # diagnostics only
```

Environment overrides for experiments (`GF_MINSCORE`, `GF_OVS`, `GF_OVO`,
`GF_MODE`, `GF_GROUPMIN`, `GF_VERBOSE`, `GF_DUMP`) are read by `gfind`; the
benchmark run does not set them, so the defaults above apply.

## Limits and known weaknesses

- Recall on small phage genomes is low (0.68 and 0.75 on dev). Short genes
  (150–400 bp) rarely reach the threshold under a model trained on a 40 kb genome.
- The GC grouping for 10–20 Mb inputs was not tested at that scale (no such data
  available locally); the 1.36 Mb synthetic mix is below the 2 Mb switch and was
  run with the switch lowered by hand.
- The TAG-sense stop set {TAA,TGA} was not verified on a real Crassvirales-like
  genome in the dev set (none has TAG-readthrough). It is chosen by the same score
  rule as the other sets.
- Candidate selection is greedy by score with overlap limits, not a joint
  optimisation over the genome. Real neighbouring genes overlapping by more than
  60 bp on the same strand are missed.
- No intergenic (non-coding) model: the background is an order-k chain fitted on
  the whole contig set, and the threshold is global.
- Start codons are chosen by the score of the coding model with fixed start priors;
  start accuracy is not optimised.

## Research and references

No web research or external program was used in this session. The design follows
the general self-training idea of GeneMark-style models (3-periodic Markov chains
trained on long ORFs, then iterated) and the ORF/overlap selection idea used by
Prodigal-type callers. No code from any listed tool was read or copied.
