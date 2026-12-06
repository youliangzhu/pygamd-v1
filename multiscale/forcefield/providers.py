"""Explicit numerical-parameter selection without material-name dispatch."""
import json
from pathlib import Path


def resolve_parameter_source(config_file):
    """Return the declared assignment method and its resolved input path."""
    config_file=Path(config_file).resolve()
    config=json.loads(config_file.read_text(encoding='utf-8'))['parameters']
    method=config['method']
    if method not in {'reference_molecule','local_environment','opls_hydrocarbon'}:
        raise ValueError('Unknown explicit numerical parameter provider')
    return method,(config_file.parent/config['path']).resolve()


def assign_from_config(graph, config_file):
    method,path=resolve_parameter_source(config_file)
    if method=='opls_hydrocarbon':
        from .hydrocarbon import assign
        return assign(graph,path)
    if method=='reference_molecule':
        from .reference import assign_reference
        return assign_reference(graph,path)
    if method=='local_environment':
        from .local_environment import assemble_local
        return assemble_local(graph,path,provenance=graph.get('provenance'))
