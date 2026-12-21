# Knotweed 0.1.0

A de novo de Bruijn graph assembler for Illumina, ONT, and HiFi reads.
The implementation is a single original C++17 program (`src/main.cpp`)
with no external libraries beyond the C++ standard library. It reads
plain or gzip-compressed FASTQ files listed in a manifest, counts
canonical k-mers, builds a directed de Bruijn graph from solid k-mers,
prunes tips and bubbles, and emits maximal non-branching unitigs as
contigs.

## Algorithm

Reads are scanned once and every k-mer is reduced to its canonical
form (the lexicographically smaller of the k-mer and its reverse
complement), encoded as a 2-bit-per-base integer, and counted in a
custom open-addressing hash table. The k-mer size depends on the
technologies present and the median read length: ONT data uses
k = 21, Illumina data with median length at least 80 uses k = 25,
Illumina data with median length at least 50 uses k = 21, shorter
Illumina data uses k = 15, and HiFi-only data uses k = 31. The
largest supported k is 31, which fits in a 64-bit integer.

A k-mer is called solid when its count reaches a threshold. The
default threshold is 2 for Illumina and HiFi data and 1 for ONT
data, reflecting the higher error rate of long reads. When the
k-mer count histogram shows a clear coverage peak at count 3 or
higher, the threshold is instead set to the valley between count 1
and the peak, clamped to the range 1 to 3. On the development data
the histogram decreases monotonically (many related strains at low
per-strain depth), so the default threshold of 2 is used.

Solid k-mers become directed edges in a de Bruijn graph whose nodes
are (k-1)-mers. Both orientations of every solid k-mer are inserted
and duplicates are removed. The graph is then pruned iteratively:
dead-end tips of at most 80 edges are removed (up to 6 iterations),
followed by bubble removal for alternative paths of at most 100
edges that reconverge at a branching node (up to 3 iterations).
Finally, maximal non-branching paths are traversed to produce
unitigs. Contigs shorter than 200 bp are discarded, reverse
complements are deduplicated by canonical orientation, and the
output is sorted by length descending, then lexicographically, so
the result is deterministic for identical inputs.

Gzip input is handled by a self-contained DEFLATE inflate
implementation written for this project (canonical Huffman decoding
for fixed and dynamic blocks, stored blocks, length and distance
extra bits, and gzip header parsing). Plain FASTQ files are
streamed line by line. The thread-count argument is accepted for
interface compatibility but the assembler runs single-threaded.

## Workflow

Build with `build.sh`, which compiles `src/main.cpp` with
`g++ -O3 -std=c++17 -pthread` into the `assembler` binary. Run
with:

    ./run.sh <manifest.tsv> <out.fa> <threads>

`run.sh` resolves the manifest and output paths to absolute paths
before changing into its own directory, rebuilds the binary when
`src/main.cpp` is newer than `assembler`, and then executes it.
The manifest is tab-separated with header `sample, tech, files`;
`files` is a comma-separated list of FASTQ paths relative to the
manifest, optionally gzip-compressed, with Illumina pairs listed
R1 then R2. Diagnostics (technology counts, median read length,
k, threshold, histogram, graph sizes, pruning counts) are written
to standard error; the FASTA output is written to the requested
path. Temporary and test outputs were kept outside the submitted
`assemble/` directory.

## References

- RFC 1951, "DEFLATE Compressed Data Format Specification".
- RFC 1952, "GZIP File Format Specification".
- Pevzner, P. Y., Tang, S., & Waterman, M. S. (2001). An Eulerian
  path approach to DNA sequence assembly. *Genome Research*,
  11(4), 661-666.
- Compeau, P. E. C., & Pevzner, P. A. (2013). *Bioinformatics
  Algorithms: An Active Learning Approach* (de Bruijn graph
  assembly chapters).
- Li, H. (2018). Minimap2: pairwise alignment for nucleotide
  sequences. *Bioinformatics*, 34(18), 3094-3100. (Used by the
  task scorer for chaining; not used by this assembler.)

## Development results

All measurements below use only the supplied development data
(`../dev/mini/manifest.tsv`: one Illumina sample, 661,773 read
pairs of 151 bp, 1,323,546 reads, 199,855,446 bases) and the eight
development reference FASTAs (13 sequences, 30,996,159 bp total).
Accuracy was measured by the fraction of distinct contig k-mers
present in the reference k-mer set on either strand, and by the
number of contigs of at least 500 bp with at least 90% of their
31-mers present in the references.

Final configuration (k = 25, threshold = 2): 28,421,578 solid
k-mers, graph of 56,974,646 nodes and 56,843,156 edges, tip
pruning removed 2,848,947 edges in the first iteration and bubble
pruning removed 467,203 edges in the first iteration. Output:
51,076 contigs, 21,189,085 bp total, 12,214 contigs of at least
500 bp, 1,565 of at least 1000 bp, longest contig 3,466 bp,
N50 448 bp, L50 15,449. Accuracy: 99.15% of distinct contig
31-mers occur in the references, and 12,178 of the 12,214 contigs
of at least 500 bp have at least 90% of their 31-mers in the
references. Runtime was about 2 minutes 16 seconds on the
development machine.

Tuning experiments on the same data (all single-threaded):

- k = 31, threshold 1: N50 282 bp, 1,653 contigs >= 500 bp,
  90.09% of contig 31-mers in references.
- k = 31, threshold 2: N50 441 bp, 12,128 contigs >= 500 bp,
  99.18% of contig 31-mers in references.
- k = 31, threshold 3: N50 406 bp, 8,100 contigs >= 500 bp,
  99.67% of contig 31-mers in references.
- k = 21, threshold 1: N50 271 bp, 959 contigs >= 500 bp.
- k = 27, threshold 2: N50 446 bp, 12,198 contigs >= 500 bp.
- k = 25, threshold 2 (chosen): N50 448 bp, 12,214 contigs >= 500 bp.

The gzip inflate implementation was verified against Python's
`zlib` on synthetic fixed-Huffman and dynamic-Huffman files and on
a 20,000-pair gzip subset of the development reads; plain and
gzip versions of that subset produced the same contig count.
The hidden scorer was not run, so no scorer score is reported.

## Limits

- Gzip files are decompressed whole into memory before parsing,
  so very large single FASTQ.gz files need proportional RAM.
  Plain FASTQ files are streamed.
- The assembler is single-threaded; the thread-count argument is
  accepted but ignored.
- k is capped at 31 and the graph is built from canonical
  k-mers only; paired-end information is not used for scaffolding
  or gap closing, and no separate error-correction step is
  performed beyond solid-k-mer filtering and tip/bubble pruning.
- The solid-k-mer threshold heuristic assumes a coverage peak
  when one exists; on data without a peak it falls back to the
  technology default (2, or 1 for ONT).
- ONT and HiFi behaviour is implemented (k selection, threshold
  default) but was not measured, because the development data
  contains only Illumina reads. Mixed-technology assemblies are
  therefore unmeasured.
- Contigs shorter than 200 bp are discarded, and short tips or
  bubbles beyond the pruning limits (80 and 100 edges) are kept.
- Repeats longer than k collapse in the de Bruijn graph, which
  limits contig length in repeat-rich genomes.
