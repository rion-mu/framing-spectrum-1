#!/usr/bin/env python3
"""Exact marked triangulation bridge from the fixed PD to the saved exteriors.

Only combinatorial filling, Pachner moves and combinatorial isomorphisms are
used. No claim that a triangulation is canonical is made or required.
"""
from pathlib import Path
import argparse,json,random
import snappy

if not __debug__:
    raise RuntimeError('Proof checks require ordinary Python; do not use -O or PYTHONOPTIMIZE.')

PD=[(15,20,16,21),(22,12,23,11),(10,22,11,21),(6,20,7,19),
    (16,2,17,1),(5,2,6,3),(25,12,0,13),(9,0,10,1),
    (29,25,30,24),(32,17,33,18),(30,13,31,14),(31,9,32,8),
    (33,5,34,4),(23,29,24,28),(18,35,19,26),(14,27,15,28),
    (7,27,8,26),(3,35,4,34)]

def marked(T):
    return T.triangulation_isosig(decorated=True,ignore_orientation=False,
             ignore_cusp_ordering=False,ignore_curve_orientations=False)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--source-dir',type=Path,required=True)
    ap.add_argument('--output-dir',type=Path,required=True)
    a=ap.parse_args();a.output_dir.mkdir(exist_ok=False,parents=True)
    result={}
    for tag,i,fn in [('EK',1,'Livingston_EK.tri'),('EJ',0,'Livingston_EJ.tri')]:
        seed=20261122+i
        snappy.set_rand_seed(seed);random.seed(seed)
        L=snappy.Link(PD);X=L.exterior()
        assert [[int(z) for z in row] for row in L.linking_matrix()]==[[0,1],[1,0]]
        saved=snappy.Manifold(str(a.source_dir/fn))
        found=False
        for j in range(500):
            T=X.copy();T.dehn_fill((0,1),i)
            A=T.filled_triangulation([i]).with_hyperbolic_structure()
            for k in range(10):
                for iso in A.isomorphisms_to(saved):
                    if [list(row) for row in iso.cusp_maps()[0]]==[[1,0],[0,1]]:
                        assert marked(A)==marked(saved)
                        A.save(str(a.output_dir/f'{tag}_from_PD.tri'))
                        result[tag]={'seed':seed,'filled_PD_component':i,
                            'exterior_randomizations':j,'candidate_randomizations':k,
                            'marked_triangulation_isosig':marked(A),
                            'cusp_map':[[1,0],[0,1]],'exact_combinatorial_isomorphism':True}
                        found=True;break
                if found:break
                A.randomize()
            if found:break
            X.randomize()
        assert found, 'No exact marked bridge found for '+tag
        print(tag,result[tag],flush=True)
    (a.output_dir/'exact_pd_bridge.json').write_text(json.dumps(result,indent=2))
    print('EXACT PD BRIDGES PASSED',flush=True)

if __name__=='__main__':main()
