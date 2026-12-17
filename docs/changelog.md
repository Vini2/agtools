# Changelog

```
== 1.3.1 ==

- minor updates to contigs2gfa
- implemented streaming in gfa2fasta
- implemented sequential GC calculation for unitig and contig graphs
- minor updates to improve loading

== 1.3.0 ==

- added contigs2gfa to infer contig overlap graphs from FASTA files using fixed or automatically inferred overlap lengths.
- memory-efficient overlap inference using rolling hashes, partitioned indexing and disk-backed storage.
- reduced memory usage in fastg2gfa through streaming file parsing.

== 1.2.0 ==

- replaced biopython with rsbio-seq, reading FASTA through a samtools-style .fai index
- added agtools.core.seqops.gc_count, gc_content, orient, canonical, clean, wrap
  and ambiguity_fraction
- GC content is now case-insensitive and counts the IUPAC code S, so soft-masked
  assemblies no longer under-report GC
- sequences are now returned as plain strings instead of Bio.Seq.Seq objects
- FastaParser.get_index now returns the offset of the first sequence base rather than the header line
- total length, N50 and L50 are computed from the index without reading sequence data
- added FastaParser.iter_sequences and FastaParser.iter_lengths for streaming access
- gzip-compressed inputs are now accepted for GFA, FASTG, ASQG and FASTA files
- added subcommand flye2contig to build a contig-level GFA file from a Flye assembly graph
- added separator parameter to the rename subcommand

== 1.1.2 ==

- fix issue with clean when handling myloasm GFA files

== 1.1.1 ==

- enhancements to the output handling

== 1.1.0 ==

- added subcommands gfa2fastg and gfa2asqg
- made logging to a file optional (default to stdout only)
- updated --output to take a file name instead of a folder
- major bug fix for gfa2dot abyss
- major improvements to input validation and modularity
- added more comprehensive unit tests
- minor fixes

== 1.0.2 ==

- log version, repo, command name, and parameters of a subcommand run
- minor fixes

== 1.0.1 ==

- minor updates to formatting in graph stats (in both UnitigGraph and ContigGraph)

== 1.0.0 ==

- the first major release
- major refactoring of UnitigGraph, ContigGraph and assembler-specific functions to improve performance
- removed gfa2fastg subcommand
- used in profiling for the manuscript

== 0.1.2 ==

- third alpha release
- major bug fix for fastg2gfa subcommand

== 0.1.1 ==

- second alpha release
- added new method get_contig_sequence to the ContigGraph class
- minor updates to UnitigGraph class

== 0.1.0 ==

- initial alpha release
```
