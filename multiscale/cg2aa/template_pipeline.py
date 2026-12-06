"""Execution of declared template/port configurations through run_cg2aa."""
from pathlib import Path
import json
import time

from multiscale.core.records import file_hash, write_json
from .template_graph import build_graph
from .writer import write_template_graph as write_graph


def run(config_file, document, **options):
    config_file=Path(config_file).resolve(); base=config_file.parent
    from .template_config import validate_document
    validate_document(document,base)
    if document.get('schema') != 'multiscale.cg2aa.v1':
        raise ValueError('Unsupported CG2AA configuration schema')
    allowed={'cg_xml','output','stage','graph','resume','stage_iterations','time_limit','chunk_iterations','stage_names'}
    if set(options)-allowed:
        raise ValueError('Unknown CG2AA runtime options: '+str(sorted(set(options)-allowed)))
    output=Path(options.get('output') or base/document['output']['directory']).resolve()
    stage=options.get('stage') or document['output'].get('stage','graph')
    if stage not in {'graph','initialize','relax','audit'}:
        raise ValueError('Unknown CG2AA stage')
    if options.get('time_limit',900)<=0 or options.get('chunk_iterations',30)<1:
        raise ValueError('Positive runtime and checkpoint bounds required')
    if set(options.get('stage_names') or [])-{'bonded','soft','clash','polish'}:
        raise ValueError('Unknown refinement stage')
    if output.exists() and any(output.iterdir()):
        raise ValueError('CG2AA output must be new or empty')
    if stage=='graph':
        source=Path(options.get('cg_xml') or base/document['input']['cg_xml']).resolve()
        graph=build_graph(document,base,source)
        graph['provenance'].update(config_sha256=file_hash(config_file),entrypoint='multiscale.cg2aa.run_cg2aa')
        files=write_graph(graph,output)
        result={'ok':True,'entrypoint':'multiscale.cg2aa.run_cg2aa','stage':stage,
                'counts':graph['status']['counts'],'formula':graph['status']['formula'],'files':files,
                'geometry_relaxed':False,'md_ready':False}
    else:
        from .refinement import refine_template_graph
        result = refine_template_graph(config_file, document, output, stage, options)
    write_json(output/'cg2aa_report.json',result)
    return result
