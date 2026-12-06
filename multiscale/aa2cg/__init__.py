"""AA-to-CG helpers for Multiscale."""

__all__ = ["run_aa2cg_config", "map_frame", "mapping_from_graph"]


def __getattr__(name):
    if name == "run_aa2cg_config":
        from .workflow import run_aa2cg_config
        return run_aa2cg_config
    if name in {"map_frame", "mapping_from_graph"}:
        from . import coordinates
        return getattr(coordinates, name)
    raise AttributeError(name)
