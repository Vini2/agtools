"""Check import isolation in fresh processes, independent of test collection."""

import os
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest


def _run_isolated(code, *args):
    source = str(Path(__file__).resolve().parents[1] / "src")
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join([source, env.get("PYTHONPATH", "")])
    result = subprocess.run(
        [sys.executable, "-c", textwrap.dedent(code), *map(str, args)],
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def test_help_and_version_do_not_import_command_implementations():
    _run_isolated(
        """
        import sys
        from click.testing import CliRunner
        from agtools.cli import main

        runner = CliRunner()
        for args in (["--help"], ["-h"], ["--version"]):
            result = runner.invoke(main, args, catch_exceptions=False)
            assert result.exit_code == 0, result.output
        for name in main.commands:
            result = runner.invoke(main, [name, "--help"], catch_exceptions=False)
            assert result.exit_code == 0, result.output
        assert not any(n.startswith("agtools.commands.") for n in sys.modules)
        assert not {"pandas", "numpy", "igraph", "rsbio_seq"} & sys.modules.keys()
        """
    )


def test_invoking_command_imports_only_selected_implementation(tmp_path):
    graph = tmp_path / "graph.gfa"
    graph.write_text("S\ta\tACGT\n")
    target = tmp_path / "out.fasta"
    _run_isolated(
        """
        import sys
        from pathlib import Path
        from click.testing import CliRunner
        from agtools import commands
        from agtools.cli import main

        for _ in range(2):
            result = CliRunner().invoke(
                main, ["gfa2fasta", "-g", sys.argv[1], "-o", sys.argv[2]],
                catch_exceptions=False,
            )
            assert result.exit_code == 0, result.output
        assert Path(sys.argv[2]).read_text() == ">a\\nACGT\\n"
        loaded = {
            name for name in commands.__all__
            if f"agtools.commands.{name}" in sys.modules
        }
        assert loaded == {"gfa2fasta"}, loaded
        """,
        graph,
        target,
    )


@pytest.mark.parametrize("submodule_first", [False, True])
def test_public_command_functions_support_mixed_imports(submodule_first):
    _run_isolated(
        """
        import importlib
        import inspect
        import sys
        from agtools import commands

        assert set(commands.__all__) <= set(dir(commands))
        assert not any(n.startswith("agtools.commands.") for n in sys.modules)
        for name in commands.__all__:
            if name == "__version__":
                continue
            if sys.argv[1] == "True":
                module = importlib.import_module(f"agtools.commands.{name}")
            public = getattr(commands, name)
            module = importlib.import_module(f"agtools.commands.{name}")
            assert callable(public), name
            assert public is getattr(module, name), name
            assert getattr(commands, name) is public, name
            assert inspect.signature(public) == inspect.signature(getattr(module, name))
        try:
            commands.nonexistent
        except AttributeError:
            pass
        else:
            raise AssertionError("Unknown attributes must raise AttributeError")
        """,
        submodule_first,
    )
