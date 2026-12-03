install.packages('Seurat')
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("GEOquery")
library(GEOquery)
library(Seurat)

library(dplyr)

install.packages('BiocManager')
#BiocManager::install('multtest')

install.packages('devtools')
devtools::install_github('immunogenomics/presto')

pd <- getGEO("GSE72056", GSEMatrix =TRUE)[[1]] #Download
pd1 <- pData(pd) # get the metadata

sfiles <- getGEOSuppFiles("GSE72056") #Download das SuppFiles
fnames <- rownames(sfiles) #Listagem das SuppFiles, checar qual é a de interesse
GSE72056.exprs <- read.delim(fnames[1],header=TRUE) #Importar os dados de expressão #23689  4646
head(pd1)

aux <- read.delim(fnames[1],header=TRUE,nrows=3)
rownames(aux) <- aux$Cell

aux <- aux[,-1]
aux <- as.data.frame(t(aux))

# mostra a quantidade de células para as seguintes categorias
table(aux$`malignant(1=no,2=yes,0=unresolved)`)
table(aux$`non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)`)

# renomeia as categorias do tipo celular e da malignidade
aux$`malignant(1=no,2=yes,0=unresolved)` <- as.factor(aux$`malignant(1=no,2=yes,0=unresolved)`)
levels(aux$`malignant(1=no,2=yes,0=unresolved)`) <- c("unresolved", "non-tumor", "tumor")
aux$`non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)` <- as.factor(aux$`non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)`)
levels(aux$`non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)`) <- c("unknown", "Tcell", "Bcell", "macrophage", "endothelial", "CAF", "NK")

colnames(aux) <- c("cell", "malignancy_paper","cell.type_paper")

GSE72056.exprs <- GSE72056.exprs[-c(1:3),]
GSE72056.exprs<- GSE72056.exprs[!duplicated(GSE72056.exprs$Cell), ]

rownames(GSE72056.exprs) <- GSE72056.exprs$Cell

GSE72056.exprs <- GSE72056.exprs[,-1]

# cria um objeto seurat contendo células com pelo menos 200 genes e genes em pelo menos 3 células
mce <- CreateSeuratObject(counts = GSE72056.exprs, min.cells = 3, min.features = 200, meta.data=aux) #mce 
mceData <- mce[[]]

# mostra um gráfico sobre os dados de nCount_rna e nFeature_rna sobre todas as células
grafico_seurat <- VlnPlot(mce, features = c('nCount_RNA', 'nFeature_RNA'), ncol = 2)
grafico_seurat

# separacao dos dados em camadas, tumor e nao tumor
mce[["RNA"]] <- split(mce[["RNA"]], f = mce$malignancy_paper)
mce

# Pré-processamento dos dados
mce <- NormalizeData(mce)
mce <- FindVariableFeatures(mce)
mce <- ScaleData(mce)
mce <- RunPCA(mce)

# Procura vizinhos mais proximos
mce <- FindNeighbors(mce, reduction = 'pca', dims=1:30)
mce <- FindClusters(mce, resolution=1)

# mostra diferentes gráficos sobre as células
mce <- RunUMAP(mce, reduction='pca', dims=1:30)
plota_tumor <- DimPlot(mce, group.by=c('malignancy_paper'))
plota_tipo_celula <- DimPlot(mce, group.by=c('cell.type_paper'))
plota_geral <- DimPlot(mce)
plot_cell <- DimPlot(mce, group.by=c('cell'))
DimPlot(mce, group.by=c('malignancy_paper', 'cell.type_paper'))
plota_tumor
plota_tipo_celula
plota_geral
plot_cell

options(future.globals.maxSize = 4 * 1024^3)

# Faz limpeza dos dados (RPCA)
mce = IntegrateLayers(object=mce,
                      method=RPCAIntegration,
                      orig.reduction = 'pca',
                      new.reduction = 'integrated.rpca',
                      verbose=FALSE
                      )

mce <- FindNeighbors(mce, reduction='integrated.rpca', dims=1:30)
mce <- FindClusters(mce, resolution=1)
mce <- RunUMAP(mce, dims=1:30, reduction='integrated.rpca',)

# junta as camadas / faz integração novamente
mce[["RNA"]] <- JoinLayers(mce[["RNA"]])

# mostra os gráficos sobre as células apos o rpca
plot_integrated_tumor <- DimPlot(mce, reduction='umap', group.by=c('malignancy_paper', 'cell'))
plot_integrated <- DimPlot(mce, reduction='umap', group.by = c('seurat_clusters', 'cell.type_paper'))
plot_integrated_tumor
plot_integrated
DimPlot(mce, reduction='umap', group.by=c('seurat_clusters'))

# cria um subet contendo apenas celulas tumorais
mce_tumor <- subset(mce, subset = malignancy_paper == 'tumor')

mec_tumor_view <- mce_tumor[[]]

# mostra a quantidade de celulas para cada tipo celular dentro das tumorais
valores <- rep(0L, 7)
i <- 1L
for (x in c('unknown', 'Tcell', 'Bcell', 'macrophage', 'endothelial', 'CAF', 'NK')){
  valores[i] = sum(mce_tumor$cell.type_paper == x)
  i <- i + 1L
}

# plota o grafico elbowplot para visualizar quantos pcs usar para a clusterização
ElbowPlot(
  mce_tumor,
  ndims = 20,
  reduction = "pca"
)

# realiza a clusterização das celulas tumorais e mostra diferentes graficos
mce_tumor_cluster = FindNeighbors(mce_tumor, reduction='integrated.rpca', dims = 1:10)
mce_tumor_cluster <- FindClusters(mce_tumor_cluster, resolution=0.25)
mce_tumor_cluster <- RunUMAP(mce_tumor_cluster, reduction='integrated.rpca', dims=1:10)
DimPlot(mce_tumor_cluster, reduction='umap', group.by=c('seurat_clusters', 'cell.type_paper'))

# encontra genes marcadores em cada cluster
Idents(mce_tumor_cluster) <- 'seurat_clusters'
x <- 0L
while (x < n_distinct(mce_tumor_cluster$seurat_clusters)){
  top10 <- FindMarkers(mce_tumor_cluster, ident.1 = x, only.pos = TRUE) %>%
    arrange(desc(avg_log2FC)) %>%
    head(n = 10)
  
  print(paste("Cluster:", x))
  print(top10)
  x <- x + 1L
}