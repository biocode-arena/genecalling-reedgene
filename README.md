# ReedGene

ReedGene predicts stop-terminated CDS features from FASTA using self-trained, three-periodic Markov scores and greedy overlap filtering.

| Fact | Value |
| --- | --- |
| Category | genecalling |
| Built by | Claude Haiku 5.5 (high) |
| Source | C++; 502 lines of code |

Rank 6 of 20 in the genecalling Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 83.5 | 83.4 |
| Quality | 93.4 | 95.8 |
| Speed | 49.3 | 35.7 |

## How it works

![ReedGene, genecalling, 12 stages: Read and orient contigs; Group contigs by GC; Select seeds for each stop set; Broaden the training seeds; Fit input-based group models; Assign a model to each contig; Score coding potential; Scan six reading frames; Choose a start codon; Recover edge partials; Select genes greedily; Choose a stop set and export](docs/flow.svg)

*Figure 1. How ReedGene works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

The program scans six reading frames and treats ambiguous codons as breaks.
It chooses ATG, GTG or TTG starts using coding log odds and fixed start penalties, with a fallback for missing starts at contig edges.
Length-scored ORFs seed order-2–5 coding models and whole-contig background models; five prediction rounds retrain on selected genes.
Inputs with at least 2 Mb and 50 contigs use four GC clusters, with a global model for clusters containing less than 30 kb of selected sequence.
It tests the stop sets TAA/TAG/TGA, TAA/TAG and TAA/TGA, retaining the set with the highest summed gene score.
Greedy selection limits overlap with covered bases to 60 bp on each strand.
Output consists of GFF3 CDS rows with stop-inclusive coordinates and a flag for partial starts; genes without a terminal stop are omitted.

## Design compared with established tools

![ReedGene ranks 6 of 20 in genecalling (Combined 83.5, SOTA baseline 83.4). It uses 9 ontology methods; 2 are outside the reference library (2 published in field).](docs/ontology.svg)

*Figure 2. ReedGene beside the established genecalling tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to ReedGene. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for genecalling.

### Run it on your own data

You need the DNA sequences of a genome or of metagenome contigs as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `genome.fna` | The contigs as FASTA text, not compressed. Each header line holds only the contig name, and each name occurs once. |

No argument names the genetic code: the tool chooses it from the sequences.
The benchmark held complete genomes of bacteria and archaea (0.8 to 6 Mb) and of phages (40 to 170 kb), and sets of mixed contigs of 300 bases to 30 kb.
Its genomes used the genetic codes 11, 4 and 25, and some phages read the stop codon TAG as an amino acid.
If the headers of your sequences carry a description after the contig name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' assembly.fa > genome.fna
```

Build the tool once:

```bash
(cd genecalling-reedgene/tool && bash build.sh)
```

Run the tool with three arguments: the sequences, the output file and the number of threads.

```bash
bash genecalling-reedgene/tool/run.sh genome.fna genes.gff3 8
```

`genes.gff3` is a GFF3 file with one `CDS` row for each predicted gene.
The start and the end of a row are 1-based and inclusive, and the interval includes the stop codon.
A gene that runs over the end of a contig is reported up to that end, in whole codons.
The content of the source, score, phase and attributes columns is the choice of the tool.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `e00499cbf7713415ffd093ca31ae36394d14fd0cc35f987b79490b9a0dea47b6`.
Catalog key: `genecalling/agent/claude-haiku-5-5`.


## License

See [LICENSE](LICENSE).
