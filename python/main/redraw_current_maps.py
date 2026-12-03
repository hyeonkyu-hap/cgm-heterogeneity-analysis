"""Save each of the seven revised figure panels separately as PDF and 600 dpi TIFF."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common.visibility_maps import PANEL_LABELS, render_panel


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ref',required=True,type=Path)
    parser.add_argument('--cmc',required=True,type=Path)
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--panels',nargs='+',choices=PANEL_LABELS,default=list(PANEL_LABELS))
    options=parser.parse_args()
    ref,cmc=pd.read_csv(options.ref),pd.read_csv(options.cmc)
    for name in options.panels:
        print(*render_panel(name,ref,cmc,options.out),sep='\n')


if __name__=='__main__':
    main()
