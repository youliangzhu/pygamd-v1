"""Identity-checked reading of native structure/coordinate artifacts."""
import gzip
import json
from pathlib import Path
import numpy as np
from .records import file_hash


def read_json(path):
    path=Path(path)
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix=='.gz' else raw)


def load_geometry(path, graph_directory):
    graph_path=Path(graph_directory)/'graph.json'
    graph=read_json(graph_path)
    if graph.get('schema')!='multiscale.template_graph.v1':
        raise ValueError('Expected a multiscale template graph')
    with np.load(path,allow_pickle=False) as data:
        expected=[(a['uid'],a['element']) for a in graph['atoms']]
        if list(zip(data['uid'].tolist(),data['element'].tolist())) != expected:
            raise ValueError('Coordinate atom identity/order differs from graph')
        bonds=np.array([[b['i'],b['j']] for b in graph['bonds']])
        if not np.array_equal(data['bonds'],bonds) or data['bond_orders'].tolist()!=[b['order'] for b in graph['bonds']]:
            raise ValueError('Coordinate chemical graph differs')
        xyz=np.asarray(data['xyz_nm'],dtype=float); box=np.asarray(data['box_nm'],dtype=float)
        if xyz.shape!=(len(expected),3) or not np.isfinite(xyz).all() or not np.array_equal(box,graph['box_nm']):
            raise ValueError('Invalid native coordinates/box')
        if 'bond_image_j_minus_i' in data:
            delta=xyz[bonds[:,1]]-xyz[bonds[:,0]]
            if not np.allclose(delta+box*data['bond_image_j_minus_i'],delta-box*np.rint(delta/box),atol=1e-8,rtol=0):
                raise ValueError('Bond images differ from minimum-image dynamics convention')
    graph['positions_nm']=xyz.tolist()
    graph['provenance'].update(coordinates_file=str(Path(path).resolve()),coordinates_sha256=file_hash(path),
                               graph_sha256=file_hash(graph_path),coordinates_reused=True)
    return graph
