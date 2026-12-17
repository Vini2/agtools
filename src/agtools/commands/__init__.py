"""agtools: A Software Framework to Manipulate Assembly Graphs"""

import sys
from importlib import import_module
from types import ModuleType

from agtools import __version__

__author__ = "Vijini Mallawaarachchi"
__copyright__ = "Copyright 2025, agtools Project"
__credits__ = ["Vijini Mallawaarachchi"]
__license__ = "MIT"
__version__ = __version__
__maintainer__ = "Vijini Mallawaarachchi"
__email__ = "viji.mallawaarachchi@gmail.com"
__status__ = "Production"


__all__ = [
    "__version__",
    "asqg2gfa",
    "clean",
    "component",
    "concat",
    "contigs2gfa",
    "flye2contig",
    "fastg2gfa",
    "filter",
    "gfa2adj",
    "gfa2asqg",
    "gfa2dot",
    "gfa2fasta",
    "gfa2fastg",
    "rename",
    "stats",
]


_COMMAND_NAMES = frozenset(__all__) - {"__version__"}


def __getattr__(name):
    """Load command implementations only when their public function is requested."""
    if name not in _COMMAND_NAMES:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module = import_module(f".{name}", __name__)
    command = getattr(module, name)
    globals()[name] = command
    return command


def __dir__():
    return sorted(set(globals()) | _COMMAND_NAMES)


class _CommandPackage(ModuleType):
    def __getattribute__(self, name):
        value = super().__getattribute__(name)
        # Importing a submodule directly binds it on its parent package.
        # Keep the existing commands.<name>(...) API callable in that case.
        if name in _COMMAND_NAMES and isinstance(value, ModuleType):
            value = getattr(value, name)
            setattr(self, name, value)
        return value


sys.modules[__name__].__class__ = _CommandPackage
