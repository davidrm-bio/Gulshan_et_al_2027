import pathlib
from prelude_py import do, sc, pd, sns, plt, mpl, np, mpl, ad, dc
import scanpy.external  as sce
from scipy.stats import mannwhitneyu 
from cell2location.plt import plot_spatial


adata_hamza = do.io.read_h5ad(
    "/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Results/Objects/scRNA_HamzaLukas_detailedAnnotation_300425.h5ad"
)
lymph = do.io.read_h5ad(
    "/mnt/davidr/scStorage/DavidR/Requests/ForHamza/single_cell_hamza_lukas/Results/Request_25_03_24_Subclustering_Lymphatics/Lymphatic_SubCluster.h5ad"
)

adata_human = do.io.read_h5ad(
    "/mnt/davidr/scStorage/DavidR/BioData/HumanHeartAtlas/scRNAseq/Global_lognormalised.h5ad"
)
adata_human = do.get.subset(adata_human, obs_key="modality", obs_groups="snRNA", copy=True)

adata_vidal = do.io.read_h5ad(
    "/mnt/davidr/scStorage/DavidR/Spatial/Visium/Results/Objects/Scanpy/Objects_Submission/snRNA_RefAging_Manuscript.h5ad"
)
adata_vidal = do.get.subset(adata_vidal, obs_key="Experiment", obs_groups="JulianAging", copy=True)
adata_vidal.X = adata_vidal.layers["logcounts"].copy()


# ! Figure 1A - Heatmap of Log2FC of TF (Young Vs Old)
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")

# Perform DGE to identify differentially regulated TFs
sc.pp.filter_genes(lymph, min_cells=5)
tester = do.tl.DGEAnalysis(lymph, batch_key="sample", groupby="condition")
tester.mast(reference="young", groups="old")
dge = tester.get_dge["mast"]
dge_filt = dge[dge.padj < 0.05]

collectri = dc.op.collectri(organism="human")
orthologs = do.io.read_excel("/mnt/davidr/scStorage//DavidR/BioData/OrthologueList.xlsx", sheet_name="Sheet 1").set_index("HGNC.symbol")["MouseGene"].to_dict()
tfs = [orthologs[g] if g in orthologs else "none" for g in collectri.source.to_list()]
dge_filt["is_tf"] = ["TF" if g in tfs else "target" for g in dge_filt.GeneName.to_list()]
dge_filt["log_pval"] = -np.log10(dge_filt.padj)
filt_tf = dge_filt[dge_filt.is_tf == "TF"]

# Remove Stat6, Sp3, Nr1d1, Dosb, Hdac7, Ccbpb, Ccnd1 because they are lowly expressed
remove_tfs = ["Stat6", "Sp3", "Nr1d1", "Dosb", "Hadc7", "Ccbpb", "Ccnd1", "Fosb", "Hdac7", "Nfia", "Cebpb"]
filt_tf = filt_tf[~filt_tf.GeneName.isin(remove_tfs)]

fig, axs = plt.subplots(1, 1, figsize=(3, 5))
sns.heatmap(
    filt_tf.pivot(index="GeneName", columns="groups", values="log2fc").sort_values("old", ascending=False), cmap="Reds", vmin=0,
    ax=axs,  cbar_kws={"label": "log2FC"}, 
)
axs.set_xlabel("")
axs.set_ylabel("")
_ = axs.set_xticklabels(["Old"], fontsize=14, fontweight="bold")
_ = axs.set_yticklabels(axs.get_yticklabels(), fontsize=14, fontweight="bold", rotation=0)
axs.set_title("LymphEC")
plt.savefig(figure_path / "Heatmap_LymphEC_SignificantTFs_Log2fc_Filtered.pdf")
# endregion


# ! Figure 1B - Dotplot showing the expression of TFs
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")

tfs_list = ["Fos", "Jund", "Mef2a", "Klf4", "Maf", "Nfib", "Egr1", "Junb"]
do.pl.dotplot(
    adata_hamza[adata_hamza.obs.annotation.isin(["ArtEC", "VeinEC", "LymphEC", "CapEC", "EndoEC"])], x_axis="annotation", 
    features=tfs_list, cmap="RdYlBu_r", figsize=(6, 5), path=figure_path, filename="Dotplot_HamzaLukas_onlyECs_TFsSelected.pdf"
)
# endregion


# ! Figure 3A, B - Dotplot showing the expression of cytokines in mouse and human
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")

# region Mouse
adata_hamza.obs["tmp"] = adata_hamza.obs["annotation"].map({
    'ArtEC':"ECs", 'B_cells':"noECs", 'CapEC':"ECs", 'EndoEC':"ECs", 'Epi_cells':"noECs", 'Fibro_activ':"noECs",
    'Fibroblasts':"noECs", 'LymphEC':"LymphEC", 'MP':"noECs", 'MP_recruit':"noECs", 'NK':"NK", 'Neural':"noECs",
    'Pericytes':"noECs", 'SMC':"noECs", 'T_cells':"T_cells", 'VeinEC':"ECs"
})
do.pl.dotplot(
    adata_hamza[adata_hamza.obs.condition == "Old"], x_axis="tmp", features=["Tgfb1","Tgfbr1", "Tgfbr2", "Zeb2"], 
    figsize=(3.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_YoungOld_CytokinesLigansReceptors_TGFbSignaling.pdf"
)

do.pl.dotplot(
    adata_hamza[adata_hamza.obs.condition == "Old"], x_axis="tmp", features=[ "Ifng","Ifngr1", "Ifngr2", "Irf2", "Irf8"], 
    figsize=(3.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_YoungOld_CytokinesLigansReceptors_IFNgSignaling.pdf"
)

do.pl.dotplot(
    adata_hamza[adata_hamza.obs.condition == "Old"], x_axis="tmp", features=["Il6", "Il6st"], 
    figsize=(2.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_YoungOld_CytokinesLigansReceptors_IL6Signaling.pdf"
)

do.pl.dotplot(
    adata_hamza[adata_hamza.obs.condition == "Old"], x_axis="tmp", features=["Il27", "Il27ra"], 
    figsize=(2.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_YoungOld_CytokinesLigansReceptors_IL27Signaling.pdf"
)
# endregion

# region Human
adata_human.obs["condition"] = (adata_human.obs["Age"] < 60).map({True: "40-60", False: "60-75"})

lymphoid = do.get.subset(adata_human, obs_key="cell_type", obs_groups="Lymphoid", copy=True)
sc.pp.highly_variable_genes(lymphoid)
sc.pp.pca(lymphoid)
do.tl.run_harmony(lymphoid, batch_key="sangerID")
do.tl.umap_clustering(lymphoid, use_rep="X_harmony")
do.tl.auto_annot(lymphoid, cluster_key="leiden", convert=False)
do.pl.dotplot(lymphoid, x_axis="leiden", features=["CD3D", "CD4", "THEMIS", "CD79A", "NKG7", "KIT", "PTPRC", "NCR1", "CD3E"])

adata_human.obs["annotation"] = adata_human.obs["cell_type"].copy()
lymphoid.obs["annot"] = lymphoid.obs.leiden.map(
    {
        "0":"T_cells",
        "1":"T_cells",
        "2":"T_cells",
        "3":"Lymphoid",
        "4":"NK",
        "5":"T_cells",
        "6":"Lymphoid",
        "7":"Lymphoid",
        "8":"Lymphoid"
    }
)

do.utility.transfer_labels(adata_original=adata_human, adata_subset=lymphoid, original_key="annotation", subset_key="annot", original_labels="Lymphoid")
adata_human.obs["tmp"] = adata_human.obs["annotation"].map({
    'Atrial Cardiomyocyte':"noECs", 'Ventricular Cardiomyocyte':"noECs", 'Fibroblast':"noECs",
    'Endothelial cell':"ECs", 'Lymphatic Endothelial cell':"LymphEC", 'Mural cell':"noECs",
    'Mesothelial cell':"noECs", 'Neural cell':"noECs", 'Adipocyte':"noECs", 'Myeloid':"noECs", 'Lymphoid':"noECs",
    'Mast cell':"noECs", "T_cells":"T_cells", "NK":"NK"
})
do.pl.dotplot(
    adata_human[adata_human.obs.condition == "60-75"], x_axis="tmp", features=["TGFB1","TGFBR1", "TGFBR2", "ZEB2"], 
    figsize=(3.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_snRNA_HHA_CytokinesLigansReceptors_60to75_TGFbSignaling.pdf"
)

do.pl.dotplot(
    adata_human[adata_human.obs.condition == "60-75"], x_axis="tmp", features=[ "IFNG", "IFNGR1", "IFNGR2", "IRF2", "IRF8"], 
    figsize=(3.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_HHA_CytokinesLigansReceptors_IFNgSignaling.pdf"
)

do.pl.dotplot(
    adata_human[adata_human.obs.condition == "60-75"], x_axis="tmp", features=["IL6", "IL6ST"], 
    figsize=(2.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_snRNA_HHA_CytokinesLigansReceptors_60to75_IL6Signaling.pdf"
)
do.pl.dotplot(
    adata_human[adata_human.obs.condition == "60-75"], x_axis="tmp", features=["IL27", "IL27RA"], 
    figsize=(2.6, 3), var_group_rotation=45, xticks_rotation=45,  swap_axes=False,
    x_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_snRNA_HHA_CytokinesLigansReceptors_60to75_IL27Signaling.pdf"
)
# endregion

# endregion


# ! Figure 3E  - UMAP of Immune cells and expression of Ifng in NK cells
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/Bioinformatic/requests/davidr/request_261120_Mouse_cell2location_Hamza/Figures")

adata_ic = adata_hamza[adata_hamza.obs.annotation.isin(["B_cells", "MP", "MP_recruit", "NK", "T_cells"])]
sce.pp.bbknn(adata=adata_ic, batch_key="sample")
sc.tl.umap(adata_ic)
do.pl.umap(adata_ic, color="Ifng", cmap="Greens", labels="annotation", path=figure_path, filename="UMAP_SubsetImmuneCells_Ifng.pdf")
# endregion



# ! Figure 3F  - SP distribution of NK and LymphEC and co-localisation 
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/Bioinformatic/requests/davidr/request_261120_Mouse_cell2location_Hamza/Figures")
object_path = pathlib.Path("/home/drodriguez/Requests/request_261120_Mouse_cell2location_Hamza/Objects")

# Load Objects
sdata = do.io.read_h5ad(object_path /  "Visium_YoungOld_AgingProject_28August_Cleaned.h5ad")
old = do.io.read_h5ad(object_path / "Visium_Old_Hamza_Spatrained.h5ad")
young = do.io.read_h5ad(object_path / "Visium_Young_Hamza_Spatrained.h5ad")

# Compute c2l proportions
df_old = old.obsm["q95_cell_abundance_w_sf"].copy()
df_old.columns = old.uns["mod"]["factor_names"]
df_young = young.obsm["q95_cell_abundance_w_sf"].copy()
df_young.columns = young.uns["mod"]["factor_names"]

df = pd.concat([df_young, df_old])
df = df.reindex(index=sdata.obs_names)
df = df.astype(float)

abundance = df.copy()
abundance['nCells'] = abundance.sum(axis=1)

c2l_props = abundance.iloc[:,:-1].div(abundance['nCells'], axis=0)  # Compute proportions Abundance / total nCells
c2l = abundance.iloc[:,:-1].copy()
c2l_props = c2l_props.astype(float)

sdata.obsm['c2l'] = c2l.copy()
sdata.obsm['c2l_prop'] = c2l_props.copy()
sdata.obsm['c2l_prop'] = sdata.obsm['c2l_prop'].astype(float)
sdata.obs[c2l_props.columns] = sdata.obsm['c2l_prop'].values


# Look into NK and LymphEC co-localisation
abundance = c2l_props[["NK", "LymphEC"]].copy()
abundance[["sample", "condition"]] = sdata.obs[["sample", "condition"]]
abundance.loc[abundance["NK"] < 0.01, "NK"] = 0
abundance.loc[abundance["LymphEC"] < 0.01, "LymphEC"] = 0
abundance["NK_binary"] = (abundance["NK"] != 0).astype(int)
abundance["LymphEC_binary"] = (abundance["LymphEC"] != 0).astype(int)
abundance["coloc"] = abundance["NK_binary"] + abundance["LymphEC_binary"]

batch_to_spot = sdata.obs["sample"].value_counts().to_dict()

df_plot = abundance.value_counts(["sample", "condition", "coloc"]).reset_index()
df_plot = df_plot[df_plot["coloc"] == 2]
df_plot["count_norm"] = [val / batch_to_spot[batch] for batch, val in df_plot[["sample", "count"]].to_numpy()]

_, p_mann = mannwhitneyu(
    x=df_plot[df_plot["condition"] == "Young"]["count_norm"].to_numpy(),
    y=df_plot[df_plot["condition"] == "Old"]["count_norm"].to_numpy(),
    alternative="less", method="exact"
)

fig, axs = plt.subplots(1,1, figsize=(2.5, 3.2))
sns.barplot(
    df_plot, x="condition", y="count_norm", capsize=0.1, edgecolor="k", order=["Young", "Old"],
    palette={"Young":"lightgrey", "Old":"green"}, ax=axs, 
)
plotter = do.pl.StatsPlotter(axis=axs, x_axis="condition", y_axis="count_norm", ctrl="Young", groups=["Old"], pvals=[p_mann], kind="bar")
plotter.plot_stats()
sns.scatterplot(df_plot, x="condition", y="count_norm", ax=axs, color="k")
axs.set_xlabel("")
axs.set_ylabel("NK + LymphEC Spots / Total Spots", fontsize=8)
axs.set_title("Colocalization", fontsize=15)
plt.savefig(figure_path / "Barplot_NK_LymphEC_CoLocNormalisedToTotalSpots_Visium_YoungOld_MannWhitney_OneSided_Young_less_than_Old.pdf")

# Visualise co-localisation of LymphEC and NK cells
clust_labels = ['LymphEC', 'NK']
clust_col = clust_labels

for sld in sdata.obs["sample"].unique():
    slide = do.utility.select_slide(sdata, s=sld)

    with mpl.rc_context({'figure.figsize': (10, 10)}):
        fig = plot_spatial(
            adata=slide,
            # labels to show on a plot
            color=clust_col, labels=clust_labels,
            show_img=True,
            # 'fast' (white background) or 'dark_background'
            style='dark_background',
            # limit color scale at 99.2% quantile of cell abundance
            max_color_quantile=0.95,
            # size of locations (adjust depending on figure size)
            circle_diameter=6,
            colorbar_position='right',
            reorder_cmap=[0, 2, 1, 3, 4, 5, 6]
        )
    plt.savefig(figure_path / f"SP_Overlap_{sld}_NK_LymphEC.pdf")
# endregion



# ! Figure 5D  - Communication Flow CellChat
# See GenerateFigures.R




# ! Suplementary Figure 1A  - Dotplot expression of TFs in LymphEC (Young Vs Old)
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
do.pl.dotplot(
    lymph, "condition", filt_tf.GeneName.to_list(), x_categories_order=["young", "old"], figsize=(3, 5), cmap="RdYlBu_r",
    path=figure_path, filename="Dotplot_LymphEC_SignificantTFs_Filtered.pdf"
)
# endregion


# ! Suplementary Figure 1B  - UMAP Maf expression and quantification
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
do.pl.umap(adata_hamza, "Maf", split_by="condition", figsize=(10, 5), cmap="Greens", vmax=4, size=5, path=figure_path, filename="UMAPSplit_Maf_Condition_scRNA_HamzaLukas.pdf")

sc.pp.filter_genes(lymph, min_cells=5)
tester = do.tl.DGEAnalysis(adata=lymph, groupby="condition", batch_key="sample",)
tester.mast(reference="young", groups="old")
df = tester.get_dge["mast"]
print(df[df.GeneName == "Maf"])
#      GeneName     pvals      padj groups    log2fc  pts_group  pts_ref
# 6082      Maf  0.000461  0.042292    old  0.419265     0.8816   0.7942
do.pl.barplot(
    lymph, "condition", "Maf", batch_key="sample", reference="young", groups=["old"], groups_pvals = [0.042292], # P-value from MAST test
    title="Maf in LymphEC", title_fontproperties={"size":18}, path=figure_path, filename="Barplot_Maf_LymphEC_Test_Mast.pdf"
)
# endregion



# ! Suplementary Figure 1C  - Dotplot Maf expression in ECs
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
maf_genes = adata_hamza.var_names[adata_hamza.var_names.str.startswith("Maf")]
do.pl.dotplot(
    adata_hamza[adata_hamza.obs.annotation.isin(["ArtEC", "VeinEC", "LymphEC", "CapEC", "EndoEC"])], x_axis="annotation", 
    features=maf_genes, cmap="RdYlBu_r", figsize=(6, 5), path=figure_path, filename="Dotplot_HamzaLukas_onlyECs_MafFamily.pdf"
)
# endregion



# ! Suplementary Figure 1D  - UMAP Maf expression in snRNAseq and dotplot
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
do.pl.umap(adata_vidal, color="Maf", cmap="Greens", path=figure_path, filename="UMAP_Maf_snRNAVidal.pdf")
# endregion

# ! Suplementary Figure 1D  - UMAP Maf expression in Vidal?
# todo
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
do.pl.umap(adata_vidal, color="Maf", cmap="Greens", path=figure_path, filename="UMAP_Maf_snRNAVidal.pdf")

# endregion


# ! Suplementary Figure 1D  - UMAP Maf expression in HamzaLukas
# todo
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")
do.pl.dotplot(adata_hamza, x_axis="condition", features="Maf", y_axis="annot", x_categories_order=["Young", "Old"], figsize=(3, 4), path=figure_path, filename="Dotplot_Maf_YoungOld_Annot.pdf")
# endregion



# ! Suplementary Figure 3A, B  - Dotplot of cytokines in mouse and human
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures/Part2_July_2026")

genes_ligands = ["Tgfb1", "Ifng", "Il6", "Il27", ]
genes_receptors = [ "Tgfbr1", "Tgfbr2", "Ifngr1", "Ifngr2", "Il6st", "Il27ra",]

# region Mouse
do.pl.dotplot(
    adata_hamza, "condition", genes_receptors, "tmp", x_categories_order=["Young", "Old"], figsize=(9.5, 2.75), cmap="RdYlBu_r",
    largest_dot=250, y_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_HamzaLukas_CytokinesReceptors.pdf"
)
do.pl.dotplot(
    adata_hamza, "condition", genes_ligands, "tmp", x_categories_order=["Young", "Old"], figsize=(6, 2.75), cmap="RdYlBu_r",
    largest_dot=250, y_categories_order=["noECs", "NK", "T_cells", "LymphEC", "ECs"], 
    path=figure_path, filename="Dotplot_scRNA_HamzaLukas_Cytokines.pdf"
)
# endregion

# region Human
do.pl.dotplot(
    adata_human, "condition", genes_receptors, "tmp", x_categories_order=["40-60", "60-75"], figsize=(9.5, 2.75), cmap="RdYlBu_r",
    y_categories_order=["noECs", "Lymphoid","LymphEC", "ECs"],
    largest_dot=250, path=figure_path, filename="Dotplot_snRNA_HHA_CytokinesReceptors.pdf"
)
do.pl.dotplot(
    adata_human, "condition", genes_ligands, "tmp", x_categories_order=["40-60", "60-75"], figsize=(6, 2.75), cmap="RdYlBu_r",
    y_categories_order=["noECs", "Lymphoid","LymphEC", "ECs"],
    largest_dot=250, path=figure_path, filename="Dotplot_snRNA_HHA_Cytokines.pdf"
)
# endregion

# endregion



# ! Suplementary Figure 4C  - CellChat differential interactions
# See GenerateFigures.R


# ! Suplementary Figure 4D  -  UMAP of LEC subclusters 
# region
figure_path = pathlib.Path("/mnt/davidr/ZMM_shared/DavidR/Requests/Hamza/Generate_FiguresManuscriptDraft/Figures")
do.pl.density(lymph, color="Lymphatic_SubClusters", basis="X_umap", title="Subclusters in LymphEC", show=False)
plt.savefig(figure_path / "UMAPDensity_LymphECSubClusters.pdf")
# endregion
