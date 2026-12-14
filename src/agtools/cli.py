#!/usr/bin/env python3

from collections import OrderedDict
from typing import Mapping, Optional

import click

from agtools import __version__, commands
from agtools.log_config import configure_logger, logger

__author__ = "Vijini Mallawaarachchi"
__copyright__ = "Copyright 2025, agtools Project"
__credits__ = ["Vijini Mallawaarachchi"]
__license__ = "MIT"

__maintainer__ = "Vijini Mallawaarachchi"
__url__ = "https://github.com/Vini2/agtools"
__email__ = "viji.mallawaarachchi@gmail.com"
__status__ = "Production"


class OrderedGroup(click.Group):
    """custom group class to ensure help function returns commands in desired order.
    class is adapted from Максим Стукало's answer to
    https://stackoverflow.com/questions/47972638/how-can-i-define-the-order-of-click-sub-commands-in-help
    """

    def __init__(
        self,
        name: Optional[str] = None,
        commands: Optional[Mapping[str, click.Command]] = None,
        **kwargs,
    ):
        super().__init__(name, commands, **kwargs)
        #: the registered subcommands by their exported names.
        self.commands = commands or OrderedDict()

    def list_commands(self, ctx: click.Context) -> Mapping[str, click.Command]:
        return self.commands


@click.group(
    cls=OrderedGroup, context_settings=dict(help_option_names=["-h", "--help"])
)
@click.version_option(__version__, "-v", "--version", is_flag=True)
def main():
    """agtools: A Software Framework to Manipulate Assembly Graphs"""


_graph = click.option(
    "--graph",
    "-g",
    help="path(s) to the assembly graph file(s)",
    type=click.Path(exists=True),
    multiple=True,
    required=True,
)
_output = click.option(
    "--output",
    "-o",
    help="path to the output file, or '-' to write to stdout",
    type=click.Path(exists=False, dir_okay=False, allow_dash=True),
    required=True,
)
_log_file = click.option(
    "--log-file",
    "-lf",
    help="optional path to write output logs; by default no log file is created",
    type=click.Path(dir_okay=False, writable=True),
    required=False,
)


_click_command_opts = dict(
    no_args_is_help=True, context_settings={"show_default": True}
)


def _run_value_error_as_click(function, *args):
    """Convert command-layer ValueError exceptions into Click errors."""

    try:
        return function(*args)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def stats(ctx, graph, output, log_file=None):
    """Compute statistics about the graph"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Computing statistics of the graph file {graph[0]}")

    output_file = commands.stats(graph[0], output)

    logger.info(f"Computed statistics can be found in {output_file}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--prefix",
    "-p",
    help="prefix for the graph elements",
    type=str,
    default="",
    required=False,
)
@click.option(
    "--separator",
    "-s",
    help="separator placed between the prefix and the original element ID",
    type=str,
    default="_",
    show_default=True,
    required=False,
)
@_output
@_log_file
@click.pass_context
def rename(ctx, graph, prefix, separator, output, log_file=None):
    """Rename segments, paths and walks in a GFA file"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Renaming elements in graph file {graph[0]}")
    logger.info(f"Prefix used is {prefix}")
    logger.info(f"Separator used is {separator}")

    output_file = _run_value_error_as_click(
        commands.rename, graph[0], prefix, output, separator
    )

    logger.info(f"Renamed graph file is {output_file}")


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def concat(ctx, graph, output, log_file=None):
    """Concatenate two or more GFA files"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Concatenating graph files [{', '.join(graph)}]")

    output_file = commands.concat(graph, output)

    logger.info(f"Concatenated graph file is {output_file}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--min-length",
    "-l",
    help="minimum length of segments to keep",
    type=int,
    default=100,
    show_default=True,
    required=True,
)
@_output
@_log_file
@click.pass_context
def filter(ctx, graph, min_length, output, log_file=None):
    """Filter segments from GFA file"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Filtering segments in graph file {graph[0]}")
    logger.info(f"Minimum length of segments to keep is {min_length} bp")

    filtered_gfa = commands.filter(graph[0], min_length, output)

    logger.info(f"Filtered graph file is {filtered_gfa}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--fasta",
    "-f",
    help="path to the FASTA file",
    type=click.Path(exists=True),
    required=True,
)
@click.option(
    "--assembler",
    "-a",
    help="assembler name (if assembler used is myloasm)",
    type=str,
    show_default=True,
    required=False,
)
@_output
@_log_file
@click.pass_context
def clean(ctx, graph, fasta, assembler, output, log_file=None):
    """Clean a GFA file based on segments in a FASTA file"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Cleaning the graph file {graph[0]}")
    logger.info(f"Using the FASTA file {fasta}")

    cleaned_gfa = commands.clean(graph[0], fasta, assembler, output)

    logger.info(f"Cleaned graph file is {cleaned_gfa}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--fasta",
    "-f",
    help="path to the FASTA file with the final contig sequences (Flye assembly.fasta)",
    type=click.Path(exists=True),
    required=True,
)
@click.option(
    "--info",
    "-i",
    help="path to the Flye assembly metadata file (assembly_info.txt)",
    type=click.Path(exists=True),
    required=False,
)
@_output
@_log_file
@click.pass_context
def flye2contig(ctx, graph, fasta, info, output, log_file=None):
    """Build a contig-level GFA file from a Flye assembly graph

    Only Flye assemblies are supported for now.
    """

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Building a contig-level graph from {graph[0]}")
    logger.info(f"Using the contig sequences in {fasta}")

    gfa_path = _run_value_error_as_click(
        commands.flye2contig, graph[0], fasta, info, output
    )

    logger.info(f"Contig-level GFA file is written to {gfa_path}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--segment",
    "-s",
    help="segment ID",
    type=str,
    show_default=True,
    required=True,
)
@_output
@_log_file
@click.pass_context
def component(ctx, graph, segment, output, log_file=None):
    """Extract a component containing a given segment"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(
        f"Extracting from file {graph[0]} the component containing segment {segment}"
    )

    gfa_path = commands.component(graph[0], segment, output)

    logger.info(f"GFA file of the component is written to {gfa_path}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--ksize",
    "-k",
    help="k-mer size used for the assembly",
    type=int,
    default=141,
    show_default=True,
    required=True,
)
@_output
@_log_file
@click.pass_context
def fastg2gfa(ctx, graph, ksize, output, log_file=None):
    """Convert FASTG file to GFA format"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Converting FASTG file {graph[0]} to GFA format")
    logger.info(f"k-mer size {ksize} will be used as the overlap")

    gfa_path = _run_value_error_as_click(commands.fastg2gfa, graph[0], ksize, output)

    logger.info(f"GFA file is written to {gfa_path} with fixed overlap: {ksize}M")


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def gfa2fastg(ctx, graph, output, log_file=None):
    """Convert GFA file to FASTG format"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Converting GFA file {graph[0]} to FASTG format")

    fastg_path = _run_value_error_as_click(commands.gfa2fastg, graph[0], output)

    logger.info(f"FASTG file written to {fastg_path}")


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def asqg2gfa(ctx, graph, output, log_file=None):
    """Convert ASQG file to GFA format"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Converting ASQG file {graph[0]} to GFA format")

    gfa_path = _run_value_error_as_click(commands.asqg2gfa, graph[0], output)

    logger.info(f"GFA file is written to {gfa_path}")


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def gfa2asqg(ctx, graph, output, log_file=None):
    """Convert GFA file to ASQG format"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Converting GFA file {graph[0]} to ASQG format")

    asqg_path = _run_value_error_as_click(commands.gfa2asqg, graph[0], output)

    logger.info(f"ASQG file is written to {asqg_path}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--abyss",
    "-ab",
    help="use the ABySS DOT format for the output",
    is_flag=True,
    default=False,
    show_default=True,
    required=False,
)
@_output
@_log_file
@click.pass_context
def gfa2dot(ctx, graph, abyss, output, log_file=None):
    """Convert GFA file to DOT format (GraphViz)"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Converting GFA file {graph[0]} to DOT format")

    dot_path = _run_value_error_as_click(commands.gfa2dot, graph[0], abyss, output)

    logger.info(f"DOT file written to {dot_path}")


@main.command(**_click_command_opts)
@_graph
@_output
@_log_file
@click.pass_context
def gfa2fasta(ctx, graph, output, log_file=None):
    """Get segments in FASTA format"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Extracting segment sequences from {graph[0]} file in to FASTA format")

    fasta_path = _run_value_error_as_click(commands.gfa2fasta, graph[0], output)

    logger.info(f"FASTA file written to {fasta_path}")


@main.command(**_click_command_opts)
@_graph
@click.option(
    "--delimiter",
    help="delimiter for adjacency file. Supports a comma and a tab.",
    type=click.Choice(["comma", "tab"], case_sensitive=False),
    default="comma",
    show_default=True,
    required=False,
)
@_output
@_log_file
@click.pass_context
def gfa2adj(ctx, graph, delimiter, output, log_file=None):
    """Get adjacency matrix of the assembly graph"""

    begin_agtools(ctx, __version__, __url__, log_file)

    logger.info(f"Obtaining the adjacency matrix from {graph[0]}")

    adj_path = _run_value_error_as_click(commands.gfa2adj, graph[0], delimiter, output)

    logger.info(f"Adjacency matrix is written to {adj_path}")


@main.command(**_click_command_opts)
@click.option(
    "--fasta",
    "-f",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="assembled contigs in FASTA format (plain or gzip)",
)
@click.option(
    "--ksize",
    "-k",
    type=click.IntRange(min=1),
    default=None,
    help="use exactly k bases of overlap; overrides overlap bounds",
)
@click.option(
    "--min-k",
    "min_overlap",
    type=click.IntRange(min=1),
    default=21,
    show_default=True,
    help="minimum candidate k when the overlap length is unknown",
)
@click.option(
    "--max-k",
    "max_overlap",
    type=click.IntRange(min=1),
    default=255,
    show_default=True,
    help="maximum candidate k when the overlap length is unknown",
)
@_output
@_log_file
@click.pass_context
def contigs2gfa(ctx, fasta, ksize, min_overlap, max_overlap, output, log_file=None):
    """Infer a contig overlap GFA"""
    begin_agtools(ctx, __version__, __url__, log_file)
    logger.warning(
        "Inferring terminal overlaps; original assembler topology may not be recovered"
    )
    result = _run_value_error_as_click(
        commands.contigs2gfa, fasta, output, ksize, min_overlap, max_overlap
    )
    logger.info(f"Inferred contig graph written to {result}")


def begin_agtools(
    ctx: click.Context, version: str, repo_url: str, log_file: str | None = None
):
    """Log version, repo, command name, and parameters of a subcommand run."""
    configure_logger(log_file, use_stderr=ctx.params.get("output") == "-")
    logger.info("agtools: A Software Framework to Manipulate Assembly Graphs")
    logger.info(f"You are using agtools version {version}")
    if repo_url:
        logger.info(f"Repository homepage is {repo_url}")
    logger.info(f"You are running agtools {ctx.command.name}")
    logger.info("Listing parameters")

    for param, value in ctx.params.items():
        logger.info(f"Parameter: --{param.replace('_', '-')} {value}")
