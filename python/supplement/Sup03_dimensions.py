# Used by manuscript/response entries: Sup03, TableS03, TableS04
# See SOURCE_INDEX.tsv and session.trace(key) for exact role and limitations.
# === MANUSCRIPT CONNECTION (2026-11-20 audit) ===
# Artifact: Sup03 | DDRTree dimension information preservation
# Response: 4-6A
# Shared execution group: Sup03 (same run may contain DIFFERENT panels)
# Input keys: 
# Edit / trace: session.trace("Sup03")
# Verification: Source/connection audited; full numerical reproduction not verified in this environment.
# ==============================================
"""Supplementary Fig. S3 / Table S3 / Response Figure 4-6A.
Only structural preservation across 1D–4D DDRTree; no CMC or R refit.
Uses an exact saved results CSV when available; otherwise requires the original
8-metric raw input, canonical 2D coordinates/labels and saved 1D–4D coordinates.
Do not substitute the final 7671 raw CSV for the original scaling population.
"""
from pathlib import Path
import hashlib, json, re
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from sklearn.neighbors import NearestNeighbors, KNeighborsRegressor
from sklearn.model_selection import KFold
from sklearn.manifold import trustworthiness
from common.publication_style import save_figure as cgm_savefig

RANDOM_STATE = 20260910
FEATURES = ['TITR','70_to_180','above_180','hbgi','below_70','lbgi','cv_glu','mage']
LOG_FEATURES = ['above_180','hbgi','below_70','lbgi','mage']
D_METRICS = ['distance_spearman','normalized_stress','trustworthiness','continuity',
             'knn_retention','local_reconstruction_rmse','fixed_embedding_decoder_cv_rmse']


def ids(series):
    out=series.astype('string').str.strip().str.replace(r'\.0$','',regex=True)
    if out.isna().any() or out.eq('').any() or out.duplicated().any():
        raise ValueError('IDs must be complete and unique.')
    return out


def provenance(paths):
    return [{'path':str(p),'sha256':hashlib.sha256(Path(p).read_bytes()).hexdigest()} for p in paths]


def original_common_inputs(session,out):
    # Preserve source operation order: log1p and sample-SD scaling in ALL valid
    # original input rows, THEN restrict to rows with canonical coordinates/labels.
    raw_path=session.path('structural_raw')
    ddr_path=session.path('structural_coordinates')
    labels_path=session.path('structural_labels')
    raw=pd.read_csv(raw_path,dtype={'id':'string'})
    raw['id']=ids(raw['id'])
    x=raw[FEATURES].apply(pd.to_numeric,errors='raise')
    totals=x[['70_to_180','above_180','below_70']].sum(axis=1,min_count=3).dropna()
    if totals.empty or not np.allclose(totals,100,rtol=0,atol=.15):
        raise ValueError('structural_raw is not verified raw CGM (TIR+TAR+TBR).')
    for c in LOG_FEATURES:
        x[c]=np.log1p(x[c].mask(x[c]<0))
    valid=x.notna().all(axis=1)
    x=x.loc[valid];base=raw.loc[valid,['id']].reset_index(drop=True)
    means=x.mean();sds=x.std(ddof=1)
    if (sds<=0).any() or not np.isfinite(sds).all():raise ValueError('Invalid scaling SD.')
    X=((x-means)/sds).to_numpy(float)
    if not np.isfinite(X).all():raise ValueError('Non-finite structural input.')
    ddr=pd.read_csv(ddr_path,dtype={'id':'string'});ddr['id']=ids(ddr['id'])
    labels=pd.read_csv(labels_path,dtype={'id':'string'});labels['id']=ids(labels['id'])
    common=base.merge(ddr[['id','DDR_dim1','DDR_dim2']],on='id',how='left',validate='one_to_one',sort=False)
    common=common.merge(labels[['id','clinical_cluster']],on='id',how='left',validate='one_to_one',sort=False)
    mask=common[['DDR_dim1','DDR_dim2','clinical_cluster']].notna().all(axis=1)
    common=common.loc[mask].reset_index(drop=True);X=X[mask.to_numpy()]
    if len(common)!=7671:raise ValueError(f'Expected common n=7671, got {len(common)}.')
    out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame({'feature':FEATURES,'mean_after_log_transform':means.to_numpy(),
                  'sd_after_log_transform':sds.to_numpy(),'log1p':[f in LOG_FEATURES for f in FEATURES]}).to_csv(out/'preprocessing_parameters.csv',index=False)
    common.to_csv(out/'common_ID_order.csv',index=False)
    info={'sources':provenance([raw_path,ddr_path,labels_path]),
          'scaling_n':len(base),'common_n':len(common),
          'scaling':'five specified metrics log1p, all eight centered and scaled with ddof=1 before common-ID restriction'}
    return common,X,info


def validate_results(df,kind):
    key='dimension' if kind=='dimensions' else 'method'
    metrics=D_METRICS if kind=='dimensions' else [x.replace('local_reconstruction_rmse','reconstruction_rmse').replace('fixed_embedding_decoder_cv_rmse','cv_reconstruction_rmse') for x in D_METRICS]
    required=[key,'k','evaluation_n']+metrics
    missing=[c for c in required if c not in df]
    if missing:raise ValueError(f'{kind}: missing exact-result columns {missing}')
    df=df.copy()
    for c in ['k','evaluation_n']+metrics+(['dimension'] if kind=='dimensions' else []):
        df[c]=pd.to_numeric(df[c],errors='raise')
    p=df.loc[df.k.eq(15)].copy()
    expected=[1,2,3,4] if kind=='dimensions' else ['PCA','Isomap','DDRTree','Diffusion Map','UMAP']
    if p[key].duplicated().any() or set(p[key])!=set(expected):
        raise ValueError(f'{kind}: primary k=15 rows must be exactly {expected}')
    if not p.evaluation_n.eq(2000).all():raise ValueError('Published structural results require evaluation_n=2000.')
    if not np.isfinite(p[metrics].to_numpy(float)).all():raise ValueError('Non-finite structural result.')
    return df,p.set_index(key).loc[expected].reset_index()


def write_summary(df,out,name,kind,info):
    df,p=validate_results(df,kind);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    metrics=D_METRICS if kind=='dimensions' else [x.replace('local_reconstruction_rmse','reconstruction_rmse').replace('fixed_embedding_decoder_cv_rmse','cv_reconstruction_rmse') for x in D_METRICS]
    key='dimension' if kind=='dimensions' else 'method'
    headers=['Dimension' if kind=='dimensions' else 'Method','Distance Spearman','Normalized stress',
             'Trustworthiness','Continuity','kNN retention','Local reconstruction RMSE' if kind=='dimensions' else 'Reconstruction RMSE',
             'CV decoder RMSE' if kind=='dimensions' else 'CV reconstruction RMSE']
    shown=p[[key]+metrics].copy();shown.columns=headers
    for c in headers[1:]:shown[c]=shown[c].map(lambda v:f'{v:.2f}')
    shown.to_csv(out/f'{name}_copy_paste.tsv',index=False,sep='\t')
    shown.to_csv(out/f'{name}.csv',index=False)
    df.to_csv(out/f'{name}_all_k_exact.csv',index=False)
    p.to_csv(out/f'{name}_k15_exact.csv',index=False)
    (out/f'{name}.html').write_text('<meta charset="utf-8">'+shown.to_html(index=False),encoding='utf-8')
    (out/'INPUT_PROVENANCE.json').write_text(json.dumps(info,ensure_ascii=False,indent=2))
    (out/f'{name}_legend.txt').write_text(
        'Metrics were evaluated in the same 2,000 observations within this comparison. '
        'Neighborhood metrics used k = 15. Lower values indicate better performance for stress and RMSE; '
        'higher values indicate better performance for the other metrics. Fivefold cross-validation '
        'evaluated a kNN decoder of fixed embeddings; the embedding was not refitted within each fold. '
        'CV denotes cross-validation, not the coefficient of variation.')
    return shown,p


def dimension_results(session,out):
    cache=getattr(session,'_dimension_result_cache',None)
    if cache is not None and not getattr(session,'_force_revision',False):return cache
    try:p=session.path('dimension_statistics')
    except FileNotFoundError:p=None
    if p is not None:
        df=pd.read_csv(p);validate_results(df,'dimensions')
        info={'mode':'saved_exact_results','sources':provenance([p]),'seed':20260910}
    else:
        try:
            common,X,info=original_common_inputs(session,Path(out))
            directory=session.path('dimension_coordinates_dir')
        except FileNotFoundError as e:
            raise FileNotFoundError('S3/Table S3 code is present. Supply inputs.dimension_statistics OR original structural_raw, structural_coordinates, structural_labels and dimension_coordinates_dir. '+str(e)) from e
        ix=np.random.default_rng(RANDOM_STATE).choice(len(X),size=2000,replace=False)
        pd.DataFrame({'x_row':ix,'id':common.id.iloc[ix].to_numpy()}).to_csv(Path(out)/'evaluation_IDs_seed20260910.csv',index=False)
        rows=[];coord_paths=[]
        for dim in [1,2,3,4]:
            p=directory/f'DDRTree_{dim}D_coordinates.csv';coord_paths.append(p)
            coords=pd.read_csv(p,dtype={'id':'string'});coords['id']=ids(coords['id'])
            names=[f'DDR_dim{i}' for i in range(1,dim+1)]
            aligned=common[['id']].merge(coords[['id']+names],on='id',how='left',validate='one_to_one',sort=False)
            Y=aligned[names].to_numpy(float)
            if not np.isfinite(Y).all():raise ValueError(f'{dim}D: missing/non-finite coordinates.')
            xe,ye=X[ix],Y[ix]
            corr,stress=calculate_distance_metrics(xe,ye)
            for k in [10,15,30,50]:
                cv,sd=calculate_decoder_cv_rmse(xe,ye,k)
                rows.append({'dimension':dim,'evaluation_n':2000,'k':k,
                    'distance_spearman':corr,'normalized_stress':stress,
                    'trustworthiness':trustworthiness(xe,ye,n_neighbors=k),
                    'continuity':trustworthiness(ye,xe,n_neighbors=k),
                    'knn_retention':calculate_knn_retention(xe,ye,k),
                    'local_reconstruction_rmse':calculate_local_reconstruction_rmse(xe,ye,k),
                    'fixed_embedding_decoder_cv_rmse':cv,'fixed_embedding_decoder_cv_rmse_sd':sd})
        df=pd.DataFrame(rows);info.update(mode='recomputed_from_saved_embeddings',seed=RANDOM_STATE,coordinate_sources=provenance(coord_paths))
    session._dimension_result_cache=(df,info)
    return df,info


def run_dimension_table(session,out):
    df,info=dimension_results(session,out)
    return write_summary(df,out,'TableS03','dimensions',info)[0]


def run_dimension_figure(session,out):
    import matplotlib.pyplot as plt
    df,info=dimension_results(session,out)
    shown,p=write_summary(df,out,'TableS03','dimensions',info)
    metrics=['distance_spearman','trustworthiness','continuity','knn_retention','fixed_embedding_decoder_cv_rmse','normalized_stress']
    titles=['Pairwise-distance Spearman\nHigher is better','Trustworthiness\nHigher is better',
            'Continuity\nHigher is better','kNN retention\nHigher is better',
            '5-fold decoder RMSE\nLower is better','Normalized stress\nLower is better']
    colors=['#56B4E9','#009E73','#E69F00','#CC79A7']
    fig,axes=plt.subplots(2,3,figsize=(11.5,7.2))
    for ax,m,title in zip(axes.flat,metrics,titles):
        ax.plot(p.dimension,p[m],color='#4D4D4D',linewidth=1.3,zorder=1)
        ax.scatter(p.dimension,p[m],s=70,c=colors,edgecolor='black',linewidth=.5,zorder=2)
        ax.set(xticks=[1,2,3,4],xlabel='Number of DDRTree dimensions',title=title)
        ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    fig.suptitle('Preservation of the original eight-dimensional CGM structure across DDRTree dimensions (k=15)')
    fig.tight_layout(rect=[0,0,1,.95])
    cgm_savefig(fig,Path(out)/'Sup03_structural_preservation.pdf',bbox_inches='tight')
    cgm_savefig(fig,Path(out)/'Sup03_structural_preservation.tiff',dpi=600,bbox_inches='tight',pil_kwargs={'compression':'tiff_lzw'})
    plt.show();plt.close(fig)
    return shown


def calculate_distance_metrics(
    high_dimensional_data,
    low_dimensional_data,
):
    """
    Pairwise-distance Spearman:
        Higher is better.

    Normalized stress:
        Lower is better.

    Low-dimensional distances are optimally rescaled before
    calculating stress because embedding scale is arbitrary.
    """

    high_distances = pdist(
        high_dimensional_data,
        metric="euclidean",
    )

    low_distances = pdist(
        low_dimensional_data,
        metric="euclidean",
    )

    distance_spearman = spearmanr(
        high_distances,
        low_distances,
    ).statistic

    scale_factor = (
        np.dot(
            high_distances,
            low_distances,
        )
        / np.maximum(
            np.dot(
                low_distances,
                low_distances,
            ),
            1e-12,
        )
    )

    rescaled_low_distances = (
        low_distances
        * scale_factor
    )

    normalized_stress = np.sqrt(
        np.sum(
            (
                high_distances
                - rescaled_low_distances
            ) ** 2
        )
        / np.maximum(
            np.sum(
                high_distances ** 2
            ),
            1e-12,
        )
    )

    return (
        float(
            distance_spearman
        ),
        float(
            normalized_stress
        ),
    )

def calculate_knn_retention(
    high_dimensional_data,
    low_dimensional_data,
    n_neighbors,
):
    """
    Proportion of original-space nearest neighbors retained
    in the DDRTree embedding.
    """

    high_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    low_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    high_model.fit(
        high_dimensional_data
    )

    low_model.fit(
        low_dimensional_data
    )

    high_neighbors = (
        high_model.kneighbors(
            high_dimensional_data,
            return_distance=False,
        )[:, 1:]
    )

    low_neighbors = (
        low_model.kneighbors(
            low_dimensional_data,
            return_distance=False,
        )[:, 1:]
    )

    overlap_proportions = np.empty(
        len(high_dimensional_data),
        dtype=float,
    )

    for row_index in range(
        len(high_dimensional_data)
    ):

        overlap_count = len(
            set(
                high_neighbors[
                    row_index
                ]
            ).intersection(
                low_neighbors[
                    row_index
                ]
            )
        )

        overlap_proportions[
            row_index
        ] = (
            overlap_count
            / n_neighbors
        )

    return float(
        overlap_proportions.mean()
    )

def calculate_local_reconstruction_rmse(
    original_data,
    embedding_data,
    n_neighbors,
):
    """
    In-sample local reconstruction.

    The participant itself is excluded. Its original 8D values
    are predicted by the mean of neighboring participants in
    the low-dimensional embedding.
    """

    neighbor_model = NearestNeighbors(
        n_neighbors=(
            n_neighbors + 1
        ),
        metric="euclidean",
        n_jobs=-1,
    )

    neighbor_model.fit(
        embedding_data
    )

    neighbor_indices = (
        neighbor_model.kneighbors(
            embedding_data,
            return_distance=False,
        )[:, 1:]
    )

    reconstructed_data = np.mean(
        original_data[
            neighbor_indices
        ],
        axis=1,
    )

    rmse = np.sqrt(
        np.mean(
            (
                original_data
                - reconstructed_data
            ) ** 2
        )
    )

    return float(
        rmse
    )

def calculate_decoder_cv_rmse(
    original_data,
    embedding_data,
    n_neighbors,
    n_splits=5,
):
    """
    Five-fold CV of a KNN decoder from fixed DDRTree coordinates
    to the original standardized 8D features.

    This evaluates decoder generalization on a fixed embedding.
    It is not a complete refit of DDRTree within each fold.
    """

    cross_validator = KFold(
        n_splits=n_splits,
        shuffle=True,
        random_state=RANDOM_STATE,
    )

    fold_results = []


    for train_indices, test_indices in (
        cross_validator.split(
            embedding_data
        )
    ):

        decoder = KNeighborsRegressor(
            n_neighbors=n_neighbors,
            weights="distance",
            metric="euclidean",
            n_jobs=-1,
        )

        decoder.fit(
            embedding_data[
                train_indices
            ],
            original_data[
                train_indices
            ],
        )

        predicted_data = decoder.predict(
            embedding_data[
                test_indices
            ]
        )

        fold_rmse = np.sqrt(
            np.mean(
                (
                    original_data[
                        test_indices
                    ]
                    - predicted_data
                ) ** 2
            )
        )

        fold_results.append(
            fold_rmse
        )


    return (
        float(
            np.mean(
                fold_results
            )
        ),
        float(
            np.std(
                fold_results,
                ddof=1,
            )
        ),
    )


if __name__ == "__cgm_panel__":
    display(run_dimension_figure(SESSION, OUTDIR))
