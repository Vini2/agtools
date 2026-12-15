import gzip
import inspect
import random
from collections import Counter

import pytest
from click.testing import CliRunner

from agtools.cli import main
from agtools.commands.contigs2gfa import contigs2gfa


def _rc(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _links(path):
    return {
        tuple(line.split("\t")[1:])
        for line in path.read_text().splitlines()
        if line.startswith("L\t")
    }


def _oracle(records, minimum, maximum):
    oriented = [
        (name, strand, seq if strand == "+" else _rc(seq))
        for name, seq in records
        for strand in "+-"
    ]
    result = set()
    for source, (name, strand, seq) in enumerate(oriented):
        for target, (other, direction, target_seq) in enumerate(oriented):
            if (source, target) > (target ^ 1, source ^ 1):
                continue
            for length in range(
                minimum, min(maximum, len(seq) - 1, len(target_seq) - 1) + 1
            ):
                overlap = seq[-length:]
                if set(overlap) <= set("ACGT") and overlap == target_seq[:length]:
                    result.add((name, strand, other, direction, f"{length}M"))
    return result


def _selection_oracle(records, minimum, maximum):
    links = {
        link for link in _oracle(records, minimum, maximum) if int(link[-1][:-1]) % 2
    }
    ids = {name: 2 * i for i, (name, _) in enumerate(records)}
    best = [0] * (2 * len(records))
    for name, strand, other, direction, cigar in links:
        source = ids[name] + (strand == "-")
        target_end = (ids[other] + (direction == "-")) ^ 1
        length = int(cigar[:-1])
        best[source] = max(best[source], length)
        best[target_end] = max(best[target_end], length)
    support = Counter(length for length in best if length)
    return (
        max(support, key=lambda length: (support[length], length)) if support else None
    )


@pytest.mark.parametrize("seed", range(15))
@pytest.mark.parametrize("minimum,maximum", [(2, 12), (4, 4)])
def test_matches_exhaustive_oracle(tmp_path, seed, minimum, maximum):
    rng = random.Random(seed)
    records = [
        (str(i), "".join(rng.choices("ACGTN", k=rng.randint(1, 25)))) for i in range(30)
    ]
    records += [
        ("repeat", "AAAAAAAA"),
        ("repeat2", "AAAAA"),
        ("palindrome", "ACGTACGT"),
        ("identical", "AAAAAAAA"),
    ]
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(
        "".join(f">{name} description\n{seq.lower()}\n" for name, seq in records)
    )
    contigs2gfa(str(fasta), str(output), min_overlap=minimum, max_overlap=maximum)
    selected = _selection_oracle(records, minimum, maximum)
    expected = _oracle(records, selected, selected) if selected is not None else set()
    assert _links(output) == expected
    if minimum == maximum:
        contigs2gfa(
            str(fasta), str(output), ksize=minimum, min_overlap=99, max_overlap=100
        )
        assert _links(output) == _oracle(records, minimum, minimum)
    lines = output.read_text().splitlines()
    assert len([line for line in lines if line.startswith("L\t")]) == len(
        _links(output)
    )
    assert len([line for line in lines if line.startswith("S\t")]) == len(records)


def test_k_selects_exact_k_and_gzip(tmp_path):
    fasta, output = tmp_path / "in.fa.gz", tmp_path / "out.gfa"
    with gzip.open(fasta, "wt") as handle:
        handle.write(">a\nAAAAAA\n>b\nAAAAAA\n")
    contigs2gfa(str(fasta), str(output), ksize=4)
    assert _links(output)
    assert all(link[-1] == "4M" for link in _links(output))


@pytest.mark.parametrize(
    "content, message",
    [
        ("", "no contigs"),
        ("ACGT\n", "header"),
        (">\nACGT\n", "identifier"),
        (">a\nACGT\n>a\nTTTT\n", "Duplicate"),
        (">a\n", "Empty"),
        (">a\nACZ\n", "Invalid DNA"),
        (">*a\nACGT\n", "identifier"),
    ],
)
def test_invalid_input_preserves_existing_output(tmp_path, content, message):
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(content)
    output.write_text("existing")
    with pytest.raises(ValueError, match=message):
        contigs2gfa(str(fasta), str(output))
    assert output.read_text() == "existing"


@pytest.mark.parametrize(
    "kwargs", [dict(ksize=0), dict(min_overlap=0), dict(min_overlap=20, max_overlap=10)]
)
def test_invalid_bounds(tmp_path, kwargs):
    with pytest.raises(ValueError):
        contigs2gfa(str(tmp_path / "missing"), str(tmp_path / "out"), **kwargs)


@pytest.mark.parametrize(
    "min_option,max_option",
    [("--min-k", "--max-k")],
)
def test_cli_stdout_and_no_k(tmp_path, min_option, max_option):
    fasta = tmp_path / "in.fa"
    fasta.write_text(">a\nACGTTGCAA\n>b\nTGCAACCCC\n")
    kwargs = {}
    if "mix_stderr" in inspect.signature(CliRunner).parameters:
        kwargs["mix_stderr"] = False
    result = CliRunner(**kwargs).invoke(
        main,
        [
            "contigs2gfa",
            "-f",
            str(fasta),
            "-o",
            "-",
            min_option,
            "5",
            max_option,
            "5",
        ],
    )
    assert result.exit_code == 0, result.output
    assert result.stdout.startswith("H\tVN:Z:1.0")
    assert "L\ta\t+\tb\t+\t5M" in result.stdout
    assert "INFO" not in result.stdout


def test_long_contigs_only_terminal_matches(tmp_path):
    records = [
        ("a", "ACGTA" + "N" * 100000 + "GGTTA"),
        ("b", "GGTTA" + "N" * 100000 + "ACGTA"),
    ]
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    contigs2gfa(str(fasta), str(output), min_overlap=4, max_overlap=8)
    assert _links(output) == _oracle(records, 5, 5)


def test_unknown_k_default_bounds(tmp_path):
    # Disjoint base alphabets avoid incidental matches on either strand.
    for overlap, expected in [(20, False), (21, True), (255, True), (256, False)]:
        fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
        fasta.write_text(
            f">a\n{'A' * 10}{'C' * overlap}\n" f">b\n{'C' * overlap}{'A' * 10}\n"
        )
        contigs2gfa(str(fasta), str(output))
        assert (("a", "+", "b", "+", f"{overlap}M") in _links(output)) == expected
    command = main.commands["contigs2gfa"]
    defaults = {param.name: param.default for param in command.params}
    assert defaults["min_overlap"] == 21
    assert defaults["max_overlap"] == 255


@pytest.mark.parametrize("k", [1, 4])
def test_cli_known_k_uses_exact_overlap(tmp_path, k):
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(">a\nAAAAAA\n>b\nAAAAAA\n")
    result = CliRunner().invoke(
        main,
        [
            "contigs2gfa",
            "-f",
            str(fasta),
            "-o",
            str(output),
            "-k",
            str(k),
            "--min-k",
            "99",
            "--max-k",
            "100",
        ],
    )
    assert result.exit_code == 0, result.output
    assert _links(output)
    assert all(link[-1] == f"{k}M" for link in _links(output))


def test_partitions_and_fingerprint_collisions_still_use_exact_ends(
    tmp_path, monkeypatch
):
    import importlib

    module = importlib.import_module("agtools.commands.contigs2gfa")
    # A weak fingerprint deliberately collides for permutations of the same bases.
    monkeypatch.setattr(module, "_HASH_BASE", 1)
    monkeypatch.setattr(module, "_INDEX_TARGETS", 3)
    records = [
        ("a", "AAACGT"),
        ("b", "ACGTAA"),
        ("c", "CAGTAA"),
        ("d", "TTACGT"),
        ("e", "AAAAAAAA"),
        ("f", "AAAAAAA"),
    ]
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    contigs2gfa(str(fasta), str(output), min_overlap=2, max_overlap=5)
    selected = _selection_oracle(records, 2, 5)
    assert _links(output) == _oracle(records, selected, selected)


def test_unwrapped_sequences_are_read_in_bounded_chunks(tmp_path, monkeypatch):
    import importlib

    module = importlib.import_module("agtools.commands.contigs2gfa")
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    sequence = "ACGT" + "N" * (3 * module._READ_CHUNK) + "GGTT"
    fasta.write_text(">a\n" + sequence + "\n>b\nGGTTACGT\n")
    original = module.open_text
    sizes = []

    class BoundedReader:
        def __init__(self, handle):
            self.handle = handle

        def __enter__(self):
            return self

        def __exit__(self, *args):
            self.handle.close()

        def readline(self, size=-1):
            assert 0 < size <= module._READ_CHUNK
            sizes.append(size)
            return self.handle.readline(size)

    monkeypatch.setattr(module, "open_text", lambda path: BoundedReader(original(path)))
    contigs2gfa(str(fasta), str(output), ksize=4)
    assert len(sizes) > 5
    assert f"S\ta\t{sequence}\n" in output.read_text()
    assert _links(output) == _oracle([("a", sequence), ("b", "GGTTACGT")], 4, 4)


def test_memory_budget_is_checked_before_allocating_join(tmp_path, monkeypatch):
    import importlib

    module = importlib.import_module("agtools.commands.contigs2gfa")
    monkeypatch.setattr(module, "_METADATA_ALLOWANCE", 1)
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(">a\nACGT\n")
    output.write_text("existing")
    with pytest.raises(ValueError, match="4 GB memory budget"):
        contigs2gfa(str(fasta), str(output))
    assert output.read_text() == "existing"


def test_endpoint_mappings_are_bounded_windows(tmp_path, monkeypatch):
    import importlib

    module = importlib.import_module("agtools.commands.contigs2gfa")
    monkeypatch.setattr(module, "_HASH_CHUNK", 32)
    real_mmap = module.mmap.mmap
    sizes = []
    maximum = 16

    def bounded_mmap(fd, length, *args, **kwargs):
        assert 0 < length <= module.mmap.ALLOCATIONGRANULARITY + 2 * 32 * maximum
        sizes.append(length)
        return real_mmap(fd, length, *args, **kwargs)

    monkeypatch.setattr(module.mmap, "mmap", bounded_mmap)
    count = module.mmap.ALLOCATIONGRANULARITY // (2 * maximum) + 64
    rng = random.Random(328)
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(
        "".join(f">{i}\n{''.join(rng.choices('ACGT', k=40))}\n" for i in range(count))
    )
    contigs2gfa(str(fasta), str(output), ksize=maximum)
    assert sizes and max(sizes) < count * 2 * maximum


def _overlap_records(lengths, seed=237):
    rng = random.Random(seed)
    records = []
    for i, length in enumerate(lengths):
        overlap = "".join(rng.choices("ACGT", k=length))
        left = "".join(rng.choices("ACGT", k=160))
        right = "".join(rng.choices("ACGT", k=160))
        records.extend([(f"left_{i}", left + overlap), (f"right_{i}", overlap + right)])
    return records


def test_unknown_k_chooses_one_global_length_without_repeat_pair_bias(tmp_path):
    records = _overlap_records([119] * 10 + [127])
    # A repeated short end generates 36 links but only 12 endpoint votes.
    # Ten independent 119 bp overlaps have 20 endpoint votes and should win.
    rng = random.Random(847)
    short = "".join(rng.choices("ACGT", k=21))
    for i in range(6):
        records.extend(
            [
                (f"short_left_{i}", "".join(rng.choices("ACGT", k=160)) + short),
                (f"short_right_{i}", short + "".join(rng.choices("ACGT", k=160))),
            ]
        )
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    assert len(_oracle(records, 21, 21)) > len(_oracle(records, 119, 119))
    assert _selection_oracle(records, 21, 140) == 119
    contigs2gfa(str(fasta), str(output), min_overlap=21, max_overlap=140)
    expected = _oracle(records, 119, 119)
    assert len(expected) == 10
    assert _links(output) == expected
    assert {link[-1] for link in _links(output)} == {"119M"}


def test_unknown_k_prefers_longer_length_when_end_support_ties(tmp_path):
    records = _overlap_records([25, 25, 31, 31])
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    assert _selection_oracle(records, 21, 40) == 31
    contigs2gfa(str(fasta), str(output), min_overlap=21, max_overlap=40)
    assert _links(output) == _oracle(records, 31, 31)


def test_unknown_k_without_supported_length_writes_only_segments(tmp_path):
    rng = random.Random(4567)
    records = [("isolated", "".join(rng.choices("ACGT", k=150)))]
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(f">isolated\n{records[0][1]}\n")
    assert not _oracle(records, 21, 100)
    contigs2gfa(str(fasta), str(output), min_overlap=21, max_overlap=100)
    assert not _links(output)
    assert f"S\tisolated\t{records[0][1]}" in output.read_text()


def test_cli_unknown_k_reports_selected_length_and_emits_one_cigar(tmp_path):
    records = _overlap_records([31] * 3 + [25])
    fasta = tmp_path / "in.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    kwargs = {}
    if "mix_stderr" in inspect.signature(CliRunner).parameters:
        kwargs["mix_stderr"] = False
    result = CliRunner(**kwargs).invoke(
        main,
        [
            "contigs2gfa",
            "-f",
            str(fasta),
            "-o",
            "-",
            "--min-k",
            "21",
            "--max-k",
            "40",
        ],
    )
    assert result.exit_code == 0, result.output
    assert result.stdout.startswith("H\tVN:Z:1.0")
    links = [
        line.split("\t")
        for line in result.stdout.splitlines()
        if line.startswith("L\t")
    ]
    assert links and {line[-1] for line in links} == {"31M"}
    assert "Selected terminal overlap length 31 bp" in result.stderr


def test_unknown_k_ignores_more_popular_even_overlaps(tmp_path):
    records = _overlap_records([120] * 5 + [119] * 2)
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    assert len(_oracle(records, 120, 120)) > len(_oracle(records, 119, 119))
    contigs2gfa(str(fasta), str(output), min_overlap=21, max_overlap=120)
    assert _links(output) == _oracle(records, 119, 119)
    assert _links(output)


@pytest.mark.parametrize("minimum,maximum", [(22, 22), (22, 24), (21, 22)])
def test_unknown_k_even_only_matches_leave_segments(tmp_path, minimum, maximum):
    records = _overlap_records([22])
    assert _selection_oracle(records, minimum, maximum) is None
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    contigs2gfa(str(fasta), str(output), min_overlap=minimum, max_overlap=maximum)
    assert not _links(output)
    assert sum(line.startswith("S\t") for line in output.read_text().splitlines()) == 2


def test_unknown_k_checks_only_odd_lengths_after_terminal_cap(tmp_path, monkeypatch):
    import importlib

    module = importlib.import_module("agtools.commands.contigs2gfa")
    overlap = "".join(random.Random(72).choices("ACGT", k=24))
    fasta, output = tmp_path / "in.fa", tmp_path / "out.gfa"
    fasta.write_text(f">a\nN{overlap}\n>b\n{overlap}N\n")
    checked = []
    original = module._EndpointHashes.candidates

    def candidates(self, resolved=None):
        checked.append(self.length)
        return original(self, resolved)

    monkeypatch.setattr(module._EndpointHashes, "candidates", candidates)
    contigs2gfa(str(fasta), str(output), min_overlap=20, max_overlap=255)
    assert checked and max(checked) == 23
    assert all(length % 2 for length in checked)
    assert not _links(output)
