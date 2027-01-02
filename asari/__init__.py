"""Asari, trackable and scalable Python program for high-resolution metabolomics data processing."""

__version__ = "2.1.23.dev0"

# submodules are imported on first access (asari.annotate, ...), so that `import asari` and
# the command line load only what a subcommand needs
__all__ = ['annotate', 'chromatograms', 'command_line', 'constructors', 'default_parameters', 'experiment',
           'main', 'mass_functions', 'peaks', 'peek', 'samples', 'process']


def __getattr__(name):
    if name in __all__:
        import importlib
        return importlib.import_module('.' + name, __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + __all__)
