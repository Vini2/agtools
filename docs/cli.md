# agtools Command-Line Interface Reference

*agtools* provides a software framework for manipulating assembly graphs.

Run `agtools --help` or `agtools -h` to display the main help message.

```bash
Usage: agtools [OPTIONS] COMMAND [ARGS]...

  agtools: A Software Framework to Manipulate Assembly Graphs

Options:
  -v, --version  Show the version and exit.
  -h, --help     Show this message and exit.

Commands:
  stats        Compute statistics about the graph
  rename       Rename segments, paths and walks in a GFA file
  concat       Concatenate two or more GFA files
  filter       Filter segments from GFA file
  clean        Clean a GFA file based on segments in a FASTA file
  flye2contig  Build a contig-level GFA file from a Flye assembly graph
  component    Extract a component containing a given segment
  contigs2gfa  Infer a contig overlap GFA without rebuilding a de Bruijn graph
  fastg2gfa    Convert FASTG file to GFA format
  gfa2fastg    Convert GFA file to FASTG format
  asqg2gfa     Convert ASQG file to GFA format
  gfa2asqg     Convert GFA file to ASQG format
  gfa2dot      Convert GFA file to DOT format (GraphViz)
  gfa2fasta    Get segments in FASTA format
  gfa2adj      Get adjacency matrix of the assembly graph
  contigs2gfa  Infer a contig overlap GFA.
```

## `stats`

Compute statistics about the graph.

Run `agtools stats --help` or `agtools stats -h` to list the help message.

```bash
Usage: agtools stats [OPTIONS]

  Compute statistics about the graph

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* Text file containing graph statistics

## `rename`

Rename segments, paths and walks in a GFA file.

Run `agtools rename --help` or `agtools rename -h` to list the help message.

```bash
Usage: agtools rename [OPTIONS]

  Rename segments, paths and walks in a GFA file

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -p, --prefix TEXT     prefix for the graph elements  [default: ""]
  -s, --separator TEXT  separator placed between the prefix and the original
                        element ID  [default: _]
  -o, --output FILE     path to the output file, or '-' to write to stdout
                        [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format
* Prefix to prepend to segments, paths, and walks
* Separator to place between the prefix and the original ID (defaults to `_`)

**Outputs**

* Assembly graph file in GFA format with renamed elements

**Notes**

* An empty prefix (the default) leaves all element IDs unchanged.
* If renaming would produce an ID that already exists in the input file, the
  command fails with an error and writes no output. Choose a different prefix
  or separator in that case.

## `concat`

Concatenate two or more GFA files.

Run `agtools concat --help` or `agtools concat -h` to list the help message.

```bash
Usage: agtools concat [OPTIONS]

  Concatenate two or more GFA files

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Multiple assembly graph files in GFA format. You can provide each file followed by `-g`.

**Outputs**

* A concatenated assembly graph file in GFA format

## `filter`

Filter segments from a GFA file based on length.

Run `agtools filter --help` or `agtools filter -h` to list the help message.

```bash
Usage: agtools filter [OPTIONS]

  Filter segments from GFA file

Options:
  -g, --graph PATH          path(s) to the assembly graph file(s)  [required]
  -l, --min-length INTEGER  minimum length of segments to keep  [default: 100;
                            required]
  -o, --output FILE         path to the output file  [required]
  -lf, --log-file FILE      optional path to write output logs; by default no
                            log file is created
  -h, --help                Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format
* Minimum length of segments to keep

**Outputs**

* Filtered assembly graph file in GFA format

## `clean`

Clean a GFA file based on segments in a FASTA file.

Run `agtools clean --help` or `agtools clean -h` to list the help message.

```bash
Usage: agtools clean [OPTIONS]

  Clean a GFA file based on segments in a FASTA file

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -f, --fasta PATH      path to the FASTA file  [required]
  -a, --assembler TEXT  assembler name (if assembler used is myloasm)
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format
* FASTA file with segment sequences
* Name of the assembler (if applicable)

**Outputs**

* Cleaned assembly graph file in GFA format. Removes segments that are not found in the FASTA file and adds sequences if they are not present in the GFA file (to be compatible with the [GFA specification](https://gfa-spec.github.io/GFA-spec/GFA1.html)).

## `flye2contig`

Build a contig-level GFA file from a Flye assembly graph.

!!! note
    This subcommand is specific to [Flye](https://github.com/mikolmogorov/Flye). Only Flye assemblies are supported for now, and the input must be a raw Flye `assembly_graph.gfa`, which carries one `P` record per contig in the `assembly.fasta` file.

Run `agtools flye2contig --help` or `agtools flye2contig -h` to list the help message.

```bash
Usage: agtools flye2contig [OPTIONS]

  Build a contig-level GFA file from a Flye assembly graph

  Only Flye assemblies are supported for now.

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -f, --fasta PATH      path to the FASTA file with the final contig sequences
                        (Flye assembly.fasta)  [required]
  -i, --info PATH       path to the Flye assembly metadata file
                        (assembly_info.txt)
  -o, --output FILE     path to the output file, or '-' to write to stdout
                        [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Flye edge-level assembly graph file in GFA format (`assembly_graph.gfa`)
* Flye FASTA file with the final contig sequences (`assembly.fasta`)
* Flye assembly metadata file (optional; `assembly_info.txt`)

**Outputs**

* Contig-level assembly graph file in GFA format. Each `S` record is one contig of the FASTA file, carrying its sequence verbatim and tagged with `LN:i:`, and with `dp:i:` and `TP:Z:` when the metadata file is supplied. Each `L` record is an adjacency lifted from the edge-level links. Contig paths absent from the FASTA file are dropped.

See [Building a contig-level graph](examples/flye2contig.md) for a worked example.

## `component`

Extract a component containing a given segment.

Run `agtools component --help` or `agtools component -h` to list the help message.

```bash
Usage: agtools component [OPTIONS]

  Extract a component containing a given segment

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -s, --segment TEXT    segment ID  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format
* Segment ID of interest

**Outputs**

* Assembly graph file of the corresponding component in GFA format

## `fastg2gfa`

Convert a FASTG file to GFA format.

Run `agtools fastg2gfa --help` or `agtools fastg2gfa -h` to list the help message.

```bash
Usage: agtools fastg2gfa [OPTIONS]

  Convert FASTG file to GFA format

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -k, --ksize INTEGER   k-mer size used for the assembly  [default: 141;
                        required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in FASTG format
* k-mer size used for the assembly

**Outputs**

* Assembly graph file in GFA format

## `gfa2fastg`

Convert a GFA file to FASTG format.

Run `agtools gfa2fastg --help` or `agtools gfa2fastg -h` to list the help message.

```bash
Usage: agtools gfa2fastg [OPTIONS]

  Convert GFA file to FASTG format

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* Assembly graph file in FASTG format


## `asqg2gfa`

Convert an ASQG file to GFA format.

Run `agtools asqg2gfa --help` or `agtools asqg2gfa -h` to list the help message.

```bash
Usage: agtools asqg2gfa [OPTIONS]

  Convert ASQG file to GFA format

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in ASQG format

**Outputs**

* Assembly graph file in GFA format

## `gfa2asqg`

Convert a GFA file to ASQG format.

Run `agtools gfa2asqg --help` or `agtools gfa2asqg -h` to list the help message.

```bash
Usage: agtools gfa2asqg [OPTIONS]

  Convert GFA file to ASQG format

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* Assembly graph file in ASQG format

## `gfa2dot`

Convert a GFA file to GraphViz DOT format or ABySS DOT format.

Run `agtools gfa2dot --help` or `agtools gfa2dot -h` to list the help message.

```bash
Usage: agtools gfa2dot [OPTIONS]

  Convert GFA file to DOT format (GraphViz)

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -ab, --abyss          use the ABySS DOT format for the output
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* Assembly graph file in [GraphViz DOT](https://graphviz.org/doc/info/lang.html) format or [ABySS DOT](https://github.com/bcgsc/abyss/wiki/ABySS-File-Formats#dot) format.

## `gfa2fasta`

Get segments from a GFA file in FASTA format.

Run `agtools gfa2fasta --help` or `agtools gfa2fasta -h` to list the help message.

```bash
Usage: agtools gfa2fasta [OPTIONS]

  Get segments in FASTA format

Options:
  -g, --graph PATH      path(s) to the assembly graph file(s)  [required]
  -o, --output FILE     path to the output file  [required]
  -lf, --log-file FILE  optional path to write output logs; by default no log
                        file is created
  -h, --help            Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* Segment sequences in FASTA format

## `gfa2adj`

Get the adjacency matrix of the assembly graph.

Run `agtools gfa2adj --help` or `agtools gfa2adj -h` to list the help message.

```bash
Usage: agtools gfa2adj [OPTIONS]

  Get adjacency matrix of the assembly graph

Options:
  -g, --graph PATH         path(s) to the assembly graph file(s)  [required]
  --delimiter [comma|tab]  delimiter for adjacency file. Supports a comma and
                           a tab.  [default: comma]
  -o, --output FILE        path to the output file  [required]
  -lf, --log-file FILE     optional path to write output logs; by default no
                           log file is created
  -h, --help               Show this message and exit.
```

**Inputs**

* Assembly graph file in GFA format

**Outputs**

* A delimited file of the adjacency matrix

## `contigs2gfa`

Infer a contig-level overlap graph in GFA format when only assembled FASTA contigs remain.
Each input contig becomes one segment, including isolated contigs. Contigs are
never split into k-mers and no de Bruijn graph is built. 
No all-pairs sequence alignment or comparison is performed.

Run `agtools contigs2gfa--help` or `agtools contigs2gfa -h` to list the help message.

```bash
Usage: agtools contigs2gfa [OPTIONS]

  Infer a contig overlap GFA.

Options:
  -f, --fasta FILE           assembled contigs in FASTA format (plain or gzip)
                             [required]
  -k, --ksize INTEGER RANGE  use exactly k bases of overlap; overrides overlap
                             bounds  [x>=1]
  --min-k INTEGER RANGE      minimum candidate k when the overlap length is
                             unknown  [default: 21; x>=1]
  --max-k INTEGER RANGE      maximum candidate k when the overlap length is
                             unknown  [default: 255; x>=1]
  -o, --output FILE          path to the output file, or '-' to write to
                             stdout  [required]
  -lf, --log-file FILE       optional path to write output logs; by default no
                             log file is created
  -h, --help                 Show this message and exit.
```

**Inputs**

* Assembled contigs file

**Outputs**

* A GFA file of the inferred contig-level assembly graph
