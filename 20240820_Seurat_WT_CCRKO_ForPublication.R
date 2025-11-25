###packages
install.packages('remotes')
remove.packages('SeuratObject_5.1.0')
remotes::install_github("satijalab/seurat", "seurat5", quiet = TRUE)
remotes::install_version("Seurat", "4.3.0", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
remotes::install_version("SeuratObject", "4.1.4", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
install.packages('Seurat')


###LIBRARIES
library(dbplyr)
library(dplyr)
library(Seurat)
library(cowplot)
library(ggplot2)
library(Matrix)
library(patchwork)

####SETUP OBJECT
WT.data <- Read10X(data.dir="//nasr.man.ac.uk/flsrss$/snapped/replicated/grainger/Ian_Prise/scRNA_data/scRNA_WT/")

CCR2KO.data <- Read10X(data.dir="//nasr.man.ac.uk/flsrss$/snapped/replicated/grainger/Ian_Prise/scRNA_data/scRNA_CCR2KO")
WT <- CreateSeuratObject(counts = WT.data, project = "WT", min.cells = 5)
WT[["percent.mt"]] <- PercentageFeatureSet(WT, pattern = "^mt-")
WT  <- subset(WT, subset = percent.mt < 10)
WT@meta.data$HC <- "WT"
WT <- NormalizeData(WT)
WT <- ScaleData(WT, display.progress = F)

# Set up CCR2KOulated object
CCR2KO <- CreateSeuratObject(counts = CCR2KO.data, project = "CCR2KO", min.cells = 5)
CCR2KO[["percent.mt"]] <- PercentageFeatureSet(CCR2KO, pattern = "^mt-")
CCR2KO  <- subset(CCR2KO, subset = percent.mt < 10)
CCR2KO@meta.data$HC <- "CCR2KO"
CCR2KO <- NormalizeData(CCR2KO)
CCR2KO <- ScaleData(CCR2KO, display.progress = F)

immune.anchors <- FindIntegrationAnchors(object.list = c(WT,CCR2KO), dims = 1:20)
immune.combined <- IntegrateData(anchorset = immune.anchors, dims = 1:20)

DefaultAssay(immune.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
immune.combined <- ScaleData(immune.combined, verbose = FALSE)
immune.combined <- RunPCA(immune.combined, npcs = 30, verbose = FALSE)
# UMAP and Clustering

immune.combined <- FindNeighbors(immune.combined, reduction = "pca", dims = 1:15)
immune.combined <- FindClusters(immune.combined, resolution = 1.1)
immune.combined <- RunUMAP(immune.combined, reduction = "pca", dims = 1:15)



#####SAVE/LOAD RDS
#saveRDS(immune.combined,file = "//nasr.man.ac.uk/flsrss$/snapped/replicated/grainger/Ian_Prise/scRNA_data/WTandCCR2KO.rds")
#immune.combined <- readRDS(file = "//nasr.man.ac.uk/flsrss$/snapped/replicated/grainger/Ian_Prise/scRNA_data/WTandCCR2KO.rds")
immune.combined <- readRDS(file = "M:/imaging/2024/cd163 inflammation/MACS_scRNA_data_for_Tovah/WTandCCR2KO.rds")


####Subset-main sets
immune.combined_0_10<- subset(x = immune.combined, idents = c("0","1","2","4","5","7","8","9","12","13"))
####Subset-with 3 extra CCR2 KO clusters
immune.combined_0_13<- subset(x = immune.combined, idents = c("0","1","2","3","4","5","6","7","8","9","10","12","13"))
####Subset-with 3 cluster 3,6,10
immune.combined_0_3<- subset(x = immune.combined, idents = c("3","6","10"))

####SUBSET JUST WTs
immune.combined_0_10_wt<- subset(x = immune.combined_0_10, subset = orig.ident== "WT")


##ORDER by cluster type
immune.combined_0_10@active.ident <- factor(immune.combined_0_10@active.ident, 
                                            levels=c("0","13","12","8","5" ,"4","7","1","2","9"))

immune.combined_0_13@active.ident <- factor(immune.combined_0_13@active.ident, 
                                            levels=c("0","13","12","8","5" ,"4","7","1","3","2","9","6","10"))
immune.combined_0_3@active.ident <- factor(immune.combined_0_3@active.ident, 
                                            levels=c("3","6","10"))
###FEATUREPLOTS
DefaultAssay(immune.combined_0_10) <- "RNA"

FeaturePlot(immune.combined_0_10, features = ("Eng"), order=T, cols = c("grey","blue"),ncol=3,reduction = "umap", pt.size = 1.5) & xlim(-7,9) & ylim(-6,7) 

###PLOT UMAPS
DimPlot(immune.combined_0_10, reduction = "umap", pt.size = .5, group.by = "HC") & xlim(-7,9) & ylim(-6,7) &ggtitle("")
DimPlot(immune.combined, reduction = "umap", pt.size = 1.5, split.by = "HC") & xlim(-7,9) & ylim(-6,7) &ggtitle("")

##FINDMARKERS
DefaultAssay(immune.combined_0_3) <- "RNA"
immune.combined_0_3 <- JoinLayers(immune.combined_0_3)
FindAllMarkers(immune.combined_0_13, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25,test.use = "roc")->AllMarkers_13
write.table(AllMarkers_13, file = "M:/imaging/2024/cd163 inflammation/MACS_scRNA_data_for_Tovah/Markers13_4.4.0 seurat.txt",sep="\t",row.names = TRUE)

###HEATMAP
top10 <- AllMarkers_10  %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
DefaultAssay(immune.combined_0_10) <- "integrated"
DoHeatmap(immune.combined_0_10,features = c(top10$gene),size=3)  & theme(legend.position = 'none')

###plotting the modules
markers <- read.csv(file="//nasr.man.ac.uk/flsrss$/snapped/replicated/grainger/Ian_Prise/scRNA_data/Tovah_genelists/Tovah_Monocytes_list.txt",header = T)
immune.combined_0_10@assays$integrated@data@Dimnames->var_genes
intersect(markers$gene,var_genes[[1]])->marker_var_genes
markers_percent_monos <- Matrix::colSums(immune.combined_0_10@assays$integrated@data[marker_var_genes, ])/Matrix::colSums(immune.combined_0_10@assays$integrated@data)
immune.combined_0_10 <- AddMetaData(object = immune.combined_0_10, metadata = markers_percent_monos , col.name = "markers_percent_monos")
FeaturePlot(immune.combined_0_10, features = "markers_percent_monos", cols= c("grey", "blue"), reduction = "umap", order=T, pt.size = 1.5)  & xlim(-7,9) & ylim(-6,8) & ggtitle("Monocytes") 
#FeaturePlot(immune.combined_0_10, features = c(marker_var_genes[1:30]), cols= c("grey", "blue"), reduction = "umap",ncol=5)
VlnPlot(object = immune.combined_0_10,features = c("markers_percent_monos"), cols = c('0'='#F8766D','1'='#E68613','2'='#ABA300','4'='#7CAE00','5'='#00BE67', '7'='#00BFC4','8'='#00A9FF','9'='#8494FF','12'='#ED68ED','13'='#FF61CC')) & ggtitle("Monocytes")    & theme(legend.position = 'none')


