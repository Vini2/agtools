## Inferring the assembly graph from contigs

The `contigs2gfa` subcommand can be used to generate the assembly graph of the assembled contigs when the GFA file is not available. It lets you provide a specific overlap length `k` (e.g. 119, 127, etc.) if you know what the assembler used. If you don't know the exact overlap length used for the assembly, the command can still infer it based on a search over `k` values in a given range.

### Usage

```bash
# Unknown assembly k: search exact overlaps from 21 through 255 bp
agtools contigs2gfa -f contigs.fasta -o inferred.gfa

# Known assembly k: require an exact k bp overlap
agtools contigs2gfa -f contigs.fasta -k 55 -o inferred.gfa

# Control minimum and maximum k sizes
agtools contigs2gfa -f contigs.fasta.gz --min-k 51 --max-k 255 -o inferred.gfa
```

* `-f` - assembled contigs in FASTA format (plain or gzip)
* `-k`/`--ksize` - use exactly k bases of overlap; overrides overlap
* `--min-k` - minimum candidate `k` when the overlap length is unknown
* `--max-k` - maximum candidate k when the overlap length is unknown
* `-o`/`--output` - path to the output file, or '-' to write to stdout

`--ksize/-k` is optional and overrides both overlap bounds with exactly `k`. For example, `-k 119` requires a 119 bp overlap and writes `119M` link CIGARs. Unknown-k mode does not guess an assembly k.

Links encode exact, ungapped suffix-to-prefix matches on both strands, with an actual `lengthM` CIGAR. Every qualifying length is retained, so repeated ends can produce multiple links for the same oriented pair. Reciprocal links are written once. Proper self-overlaps are included as possible circular links; full-length matches and containment are excluded. Ambiguous IUPAC bases are preserved in segments but cannot support links. Matches shorter than the minimum or longer than the maximum are outside the search. Increase the upper bound when longer overlaps are expected; lowering the minimum increases false connections through short repeats.

### Interpretation

This reconstructs sequence-supported contig connectivity, not the original SPAdes (or other assembler) graph. Contigs can have lost repeat branches, trimmed overlap sequences, or scaffold gaps; those missing adjacencies cannot be recovered from this input. Exact terminal repeats can also suggest connections that never existed in the assembly. No read evidence, approximate alignment, transitive reduction, or assembler-specific topology is inferred. Use an existing FASTG/GFA or assembler metadata when original topology is needed.

### Scaling and memory

Only the first and last `--max-k` bases of each contig participate in overlap discovery (exactly k bases when `-k` is set). The FASTA is read in 64 KiB chunks, including unwrapped sequence lines. Sequence bodies are copied unchanged to a temporary GFA spool; they are never indexed or retained in RAM. Names and the bounded ends are stored on disk. A small SQLite cache checks identifier uniqueness without retaining a Python set of all names.

!!! note
    The most supported overlap length may differ from the `k` value used in the assembler.