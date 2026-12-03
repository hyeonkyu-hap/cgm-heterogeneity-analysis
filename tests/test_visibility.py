"""Check all seven map exports with synthetic, study-shaped inputs."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import fitz
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python'))
from common.visibility_maps import (BODY, CGM, CLINICAL, METAB, BRANCHES,
                                    PANEL_LABELS, PHENO, render_panel)


def main():
    rng=np.random.default_rng(122)
    ref=pd.DataFrame({'DDR_dim1':rng.uniform(-1.4,2.25,7671),
                      'DDR_dim2':rng.uniform(-.9,.525,7671)})
    n=832
    q=pd.DataFrame({'ID':[f'SYNTHETIC_{i}' for i in range(n)],
                    'snap_dim1':rng.uniform(-1.4,2.25,n),
                    'snap_dim2':rng.uniform(-.92,.52,n)})
    counts=[27,77,109,141,478]
    q['mapped_clinical_cluster']=np.repeat(list(PHENO),counts)
    for k,_ in CGM+BODY+METAB+CLINICAL:
        q[k]=rng.uniform(1,90,n)
    for _, col, count in BRANCHES:
        q[col]=np.r_[np.linspace(0,1,count), np.full(n-count,np.nan)]
    q['Insulin_Code_yes']=0
    drugs=['Metformin','Dppiv','SU','SGLT2i','TZD']
    q[drugs]=0
    counter=0
    for (key,(_,nonusers)),size in zip(PHENO.items(),counts):
        affected=q.index[counter+nonusers:counter+size]
        for row in affected:
            q.loc[row,drugs[:1+(row%len(drugs))]]=1
        counter+=size
    q['Medication_Count']=q[drugs].sum(axis=1)
    with TemporaryDirectory() as tmp:
        for name,label in PANEL_LABELS.items():
            a,b=render_panel(name,ref,q,tmp,tiff_dpi=100)
            with fitz.open(a) as pdf:
                assert len(pdf)==1 and pdf[0].get_text().splitlines()[0]==label
            with Image.open(b) as raster:
                assert raster.n_frames==1 and raster.info['dpi']==(100.0,100.0)
        assert len(list(Path(tmp).iterdir()))==14
    print('PASS: seven visual-only panels and 14 individually named outputs.')


if __name__=='__main__':
    main()
