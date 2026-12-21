import pathlib
import os

from prelude_py import do, np, sc, plt, sns, mpl, ad, pd

import cell2location
from cell2location.models import RegressionModel


# region Helper Fxs


# Quality-Control
def ref_gene_selection(anndata: ad.AnnData,
                       cell_count: int = 5,
                       cell_fraction: float = 0.03,
                       expr_saving: float = 1.12) -> ad.AnnData:
    """
    Perform a permissive gene selection proposed and recommended by cell2location on the reference
    sc/snRNAseq data. Keeps markers of rare genes while removing most of the uninformative genes.
    Filter genes base on three parameters: 1) remove genes present in low number of cells, 2) remove
    genes only present in specific fraction of cells, and 3) include genes whose average expression is
    above the cutoff for the cells that fall in the previous two categories.

    :param anndata: reference anndata object
    :param cell_count: minimum number of cells that have to contain the gene
    :param cell_fraction: minimum fraction of cells that must contain the gene
    :param expr_saving: average expression cutoff for 'saving' the genes excluded previously
    :return: filtered anndata object
    """
    from cell2location.utils.filtering import filter_genes
    selected = filter_genes(anndata, cell_count_cutoff=cell_count, cell_percentage_cutoff2=cell_fraction,
                            nonz_mean_cutoff=expr_saving)
    return anndata[:, selected].copy()


def extract_signature_anndata(anndata: ad.AnnData) -> pd.DataFrame:
    """
    Extract reference cell types signatures as a pandas dataframe. Needed for the step 2
    of the cell2location pipeline (Mapping from sc/snRNA to Spatial Transcriptomics). This
    function takes the trained anndata object directly. As an alternative you can use
    ``extract_signature_load`` providing the path and filename to the trained anndata object
    :param anndata: trained anndata object
    :return: dataframe with signatures
    """
    # Export estimated expression in each cluster
    if 'means_per_cluster_mu_fg' in anndata.varm.keys():
        inf_aver = anndata.varm['means_per_cluster_mu_fg'][[f'means_per_cluster_mu_fg_{i}'
                                                            for i in anndata.uns['mod']['factor_names']]].copy()
    else:
        inf_aver = anndata.var[[f'means_per_cluster_mu_fg_{i}'
                                for i in anndata.uns['mod']['factor_names']]].copy()
    inf_aver.columns = anndata.uns['mod']['factor_names']
    return inf_aver


def extract_signature_load(path: str, filename: str) -> pd.DataFrame:
    """
    Extract reference cell types signatures as a pandas dataframe. Needed for the step 2
    of the cell2location pipeline (Mapping from sc/snRNA to Spatial Transcriptomics).
    :param path: path to folder with anndata object
    :param filename: name of the anndata object
    :return: dataframe with signatures
    """
    anndata = sc.read_h5ad(os.path.join(path, filename))
    # Export estimated expression in each cluster
    if 'means_per_cluster_mu_fg' in anndata.varm.keys():
        inf_aver = anndata.varm['means_per_cluster_mu_fg'][[f'means_per_cluster_mu_fg_{i}'
                                                            for i in anndata.uns['mod']['factor_names']]].copy()
    else:
        inf_aver = anndata.var[[f'means_per_cluster_mu_fg_{i}'
                                for i in anndata.uns['mod']['factor_names']]].copy()
    inf_aver.columns = anndata.uns['mod']['factor_names']
    return inf_aver


def estimate_signatures(anndata: ad.AnnData,
                        batch_col: str,
                        celltype_col: str,
                        fig_path: str,
                        object_path: str,
                        model_path: str,
                        filename_prefix: str,
                        epochs: int = 400,
                        gpu: bool = False,
                        categ_covar: list = None,
                        cont_covar: list = None) -> tuple:
    """**Step 1 of cell2location pipeline.**

    Estimate the reference cell type signatures. Unnormalised raw expression counts need to be provided.
    Several paramaters need to be specified for the model  including batch information and celltype annotation.
    Additionally, categorial and or continuous covariates can be specified (E.g., correct for using different Methods,
    technologies (scRNA, snRNA). Should not be biologically-relevant factors). Specify output folders for the QC plots,
    anndata object and model as well a filename_prefix

    :param anndata: reference anndata object
    :param batch_col: obs column with batch information (E.g., Sample)
    :param celltype_col: obs column with CellType annotation
    :param fig_path: figure output folder
    :param object_path: anndata folder
    :param model_path: output folder to save the model
    :param filename_prefix: prefix use for all the Plots, anndata, model output
    :param epochs: Default 400
    :param gpu: use GPU. Default False
    :param categ_covar: categorical covariates (Optional)
    :param cont_covar: continuous covariates (Optional)
    :return: tranined anndata, model
    """
    import cell2location
    from cell2location.models import RegressionModel

    # Prepare the anndata object for the regression model
    cell2location.models.RegressionModel.setup_anndata(adata=anndata,
                                                       batch_key=batch_col,
                                                       labels_key=celltype_col,
                                                       # Technical effects
                                                       categorical_covariate_keys=categ_covar,
                                                       continuous_covariate_keys=cont_covar
                                                       )
    # Create the regression model
    model = RegressionModel(anndata)
    model.view_anndata_setup()  # Visualise the model

    model.train(max_epochs=epochs, batch_size=10000)  # Train the model

    # Export the estimated cell abundance
    anndata = model.export_posterior(anndata, sample_kwargs={
        'num_samples': 1000,
        'batch_size': 10000,  # Modify this if too big for the GPU
        #'use_gpu': gpu,
    })

    # Save the model
    model.save(os.path.join(model_path, filename_prefix + '_RefModel'), overwrite=True)

    # Save the anndata trained
    anndata.write(os.path.join(object_path, filename_prefix + '_Reftrained.h5ad'))

    # Save QC Plots in a Sub-Folder
    try:
        os.makedirs(os.path.join(fig_path, 'RefModel_QC'))
    except FileExistsError:
        pass
    plt.figure()
    model.plot_history(50)  # Plot the ELBO loss removing first 50 values
    plt.savefig(os.path.join(fig_path, 'RefModel_QC', filename_prefix + '_ModelHistory.svg'), bbox_inches='tight')
    plt.figure()
    model.plot_QC()
    plt.savefig(os.path.join(fig_path, 'RefModel_QC', filename_prefix + '_ReconstructionAccuracy.svg'),
                bbox_inches='tight')
    return anndata, model


def spatial_mapping(anndata: ad.AnnData,
                    df_signature: pd.DataFrame,
                    n_cells: int,
                    spatial_batch_key: str,
                    fig_path: str,
                    object_path: str,
                    model_path: str,
                    filename_prefix: str,
                    alpha: int = 20,
                    epochs: int = 30_000,
                    gpu: bool = True):
    """**Step 2 of cell2location pipeline.**

    Estimate the abundance of reference cell type in spatial data. Un-normalised spatial data, which needs to
    be pre-processed to remove mitochondrial genes must be provided. Additionally, a dataframe with the cell
    signatures (run ``estimate_signatures`` and ``extract_signature_anndata``). Two hyperparameters have to be
    provided:

    * expected number of cells in each spot (can be estimated from paired histology images),
    * detection alpha to improve accuracy and sensitivity on datasets with large technical variability in RNA sensitivity
      within the slide batch (Recommended 20 for high technical variability or 200 for low technical effects).

    This function will do a pre-process to keep only shared genes between the anndata and the signature table
    Indicate figure path, object path and model path as well as filename prefix to save the output of the training.
    The recommendation for training the model is 30,000 epochs. Less epoch might lead to an incomplate training

    :param anndata: anndata object with spatial transcriptomics data
    :param df_signature: reference cell type signatures
    :param n_cells: number of cells per location
    :param spatial_batch_key: obs column with sample information on the anndata
    :param alpha: regularisation of per-location normalisation. Default 20 (High technical variability)
    :param fig_path: figure path
    :param object_path: object path
    :param model_path: mode path
    :param filename_prefix: prefix for the files generated
    :param epochs: Default 30,000 (Should not be lower)
    :param gpu: use gpu for the training. Default False
    :return: trained anndata, model
    """
    import cell2location

    # Find shared genes for the spatial mapping
    intersect = np.intersect1d(anndata.var_names, df_signature.index)
    anndata = anndata[:, intersect].copy()
    df_signature = df_signature.loc[intersect, :].copy()

    # Create and train the model
    cell2location.models.Cell2location.setup_anndata(adata=anndata, batch_key=spatial_batch_key)

    model = cell2location.models.Cell2location(
        anndata, cell_state_df=df_signature,
        N_cells_per_location=n_cells,  # hyper-prior which can be estimated from paired histology
        detection_alpha=alpha,  # control normalisation of within-experiment variation in RNA detection
        # A_factors_per_location=4.0,  # expected number of cells per location
        # B_groups_per_location=2.0  # expected number of co-located cell type groups per location
    )

    model.view_anndata_setup()  # Visualise the model

    model.train(max_epochs=epochs,
                batch_size=None,  # Use the full data for training
                train_size=1,  # Use all data points
                )  # Train the model

    # Export the estimated cell abundance
    anndata = model.export_posterior(anndata, sample_kwargs={
        'num_samples': 1000,
        'batch_size': model.adata.n_obs,  # Modify this if too big for the GPU
        #'use_gpu': gpu,
    })

    # Save the model
    model.save(os.path.join(model_path, filename_prefix + '_SpaModel'), overwrite=True)

    # Save the anndata trained
    anndata.write(os.path.join(object_path, filename_prefix + '_Spatrained.h5ad'))

    # Save QC Plots in a Sub-Folder
    try:
        os.makedirs(os.path.join(fig_path, 'SpaModel_QC'))
    except FileExistsError:
        pass
    plt.figure()
    model.plot_history(1000)  # Plot the ELBO loss removing first 50 values
    plt.savefig(os.path.join(fig_path, 'SpaModel_QC', filename_prefix + '_ModelHistory.svg'), bbox_inches='tight')
    plt.figure()
    model.plot_QC()
    plt.savefig(os.path.join(fig_path, 'SpaModel_QC', filename_prefix + '_ReconstructionAccuracy.svg'),
                bbox_inches='tight')
    return anndata, model
# endregion


main_path = pathlib.Path("/home/drodriguez/Requests/request_261120_Mouse_cell2location_Hamza/")
figure_path = main_path / "Figures"
object_path = main_path / "Objects"

print("Loading Data")
adata = do.io.read_h5ad(object_path / "snRNA_Denada_25035_mouse_HeartLV_22Sample_AgingTimecourse.h5ad")
sdata = do.io.read_h5ad(object_path / "Visium_YoungOld_AgingProject_28August_Cleaned.h5ad")


# region  Pre-processing
# Check CellTypes in the snRNAseq 
print("Annotating NK cells")
adata_tcells = adata[adata.obs.annotation == "T_cells"].copy()
do.tl.umap_clustering(adata_tcells, use_rep="X_scANVI")
#do.pl.umap(adata_tcells, color=["leiden", "Ptprc", "Nkg7", "Ncr1", "Themis", "Cd3d"], ncols=3, figsize=(8, 5))
adata_tcells.obs["annot"] = adata_tcells.obs["leiden"].map({
    "0":"NK", 
    "1":"T_cells", 
    "2":"T_cells", 
    "3":"T_cells", 
    "4":"T_cells", 
    "5":"T_cells", 
    "6":"T_cells", 
    "7":"T_cells", 
    "8":"T_cells"
})
adata.obs["annotation_detail"] = adata.obs["annotation"].copy()
do.utility.transfer_labels(adata_original=adata, adata_subset=adata_tcells, original_key="annotation_detail", original_labels=["T_cells"], subset_key="annot")
#adata.uns["annotation_detail_colors"] = do.utility.get_hex_colormaps("tab30")[:adata.obs["annotation_detail"].nunique()]
#do.pl.umap(adata, color="annotation_detail")

# Remove Mix Celltypes
adata_subset = do.get.subset(adata, obs_key="annotation_detail", obs_groups=["EC_Fibro", "EC_Myeloid", "Fibro_Myeloid"], comparison="exclude", copy=True)
adata_subset.X = adata_subset.layers["counts"].copy()

print(adata_subset.obs.value_counts("annotation_detail"))

# CleanUp Visium and snRNAseq
remove_obs = [ 'Adip', 'ArtEC', 'B_cells', 'CM', 'CapEC', 'EndoEC', 'Fibroblasts', 'Fibro_activ', 'LymphEC', 'MP', 'Epi_cells', 'Ccr2+MP', 'Pericytes', 'SMC', 'T_cells', 'VeinEC',]
for col in remove_obs:
    del sdata.obs[col]
sdata.X = sdata.layers["counts"].copy()

common_genes = sdata.var_names.intersection(adata_subset.var_names)

adata_subset = adata_subset[:, common_genes].copy()
sdata = sdata[:, common_genes].copy()
# endregion



# region Train snRNAseq
if not os.path.exists(main_path / "Ref_snRNA_MouseTimecourse.pkl"):
    print("Selection of genes in reference")
    adata_ref = ref_gene_selection(adata_subset, 3, 0.03, 1.12)

    # Prepare the anndata object for the regression model
    cell2location.models.RegressionModel.setup_anndata(
        adata=adata_ref,
        batch_key='batch',
        labels_key='annotation_detail',
        # Technical effects
        categorical_covariate_keys=['seq_run'], # Correct for this
        layer='counts'
    )
    # Create the regression model
    model = RegressionModel(adata_ref)
    model.view_anndata_setup()  # Visualise the model

    print("Training Reference")
    model.train(max_epochs=450, batch_size=2500)  # Train the model

    plt.figure()
    model.plot_history(50)  # Plot the ELBO loss removing first 50 values
    model.save(main_path / "Ref_snRNA_MouseTimecourse.pkl", save_anndata=True)
else:
    model = cell2location.models.RegressionModel.load(main_path / "Ref_snRNA_MouseTimecourse.pkl")

    # Export the estimated cell abundance
    adata_ref = model.export_posterior(model.adata, sample_kwargs={
        'num_samples': 1000,
        'batch_size': 2500,  # Modify this if too big for the GPU
        #'use_gpu': True,
    })

model.plot_QC()
plt.savefig(figure_path / "ModelRef_QC.pdf")

adata_ref.write(object_path / 'Ref_snRNA_trained.h5ad')


# region Train Cell2location
sdata.X = sdata.layers['counts'].copy()
young = sdata[sdata.obs['condition'].isin(['Young'])].copy()
old = sdata[sdata.obs['condition'].isin(['Old'])].copy()

df_aging = extract_signature_anndata(adata_ref)

print("Training Old")
old, mod_old = spatial_mapping(
    old,  # Visium Old Slide
    df_aging,  # Reference signature
    8,  # Number of cells per spot
    'sample',  # Obs col with sample ID
    str(figure_path),  # Path to save QC plots
    str(object_path),  # Path to save H5AD file
    str(main_path),  # Path to save the model
    'Visium_Old_Hamza',  # Unique ID for filenames
    20,  # alpha hyperparameter
    30000,  # epochs
    True)  # use GPU

print ("Training Young")
young, mod_young = spatial_mapping(
    young,  # Visium Slide
    df_aging,  # Reference signature
    8,  # Number of cells per spot
    'sample',  # Obs col with sample ID
    str(figure_path),  # Path to save QC plots
    str(object_path),  # Path to save H5AD file
    str(main_path),  # Path to save the model
    'Visium_Young_Hamza',  # Unique ID for filenames
    200,  # alpha hyperparameter
    30000,  # epochs
    True)  # use GPU
# endregion
