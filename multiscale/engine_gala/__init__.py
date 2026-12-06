"""Explicit numeric-model adapter to the installed poetry.cu_gala backend.

Importing this namespace never imports the GPU engine.  Numerical validation
is a separate, bounded subprocess operation; preparing a model is not a pass.
"""

from .adapter import prepare_model
from .reference import evaluate

__all__ = ["prepare_model", "evaluate"]
