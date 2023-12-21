# Muscle : semi-non negative joint decomposition of multiple single cell tensors



![](https://github.com/kp223/Muscle/blob/main/figures/Figure_intro.jpg)

## Muscle Usage

### 1. Preparation


First of all, before cloning the muscle github package, go to the right directory that you would like to implement Muscle. In the cmd terminal, do

```
cd {Muscle directory}
```

then go on to the next step. {Muscle directory} could be /Users/kp223/Muscle.


#### 1. Repository clone

For cloning the github repository, again on the cmd terminal, run the linux code 

```
git clone https://github.com/kp223/Muscle.git
```

For R, we need the requirements as below : 


-   R: [R installation](https://www.r-project.org)  (>=4.2.1)
-   parallel (Not required, but highly recommended)

#### 2. Install/load required R packages

In R, run those codes that download the required packages for running Muscle.

```
install.packages('pacman')
pacman::p_load(MASS,Matrix,dplyr,rTensor,reshape2,Rcpp,RcppArmadillo,foreach,inline,parallel,doParallel,RSpectra,qs,gtools,purrr,furrr)
```



### 2. Code description
This section gives instruction for running the example data [(Liu et al. 2021 data)](https://www.nature.com/articles/s41586-020-03182-8).
Data can be downloaded from [this link](https://zenodo.org/records/10408523) under the folder **Liu2021**. Make sure that you download the data to the directory (or folder) that you cloned Muscle to. e.g., If the directory of Muscle is '/Users/kp223/Muscle', the directory for the data you downloaded from the link should be '/Users/kp223/Muscle/data'. Make sure to unzip the downloaded data folder from the drive, and make sure to unpack the compressed ".gz" files using the code below.

```
gunzip /{Muscle directory}/data/Liu2021/*.gz
```


- a. First change directory to **wrapper** as below in terminal. The {Muscle directory} is going to be the directory that you cloned the Muscle. e.g., 
{Muscle directory} can be /Users/kp223/Muscle.

```
cd /{Muscle directory}/code/wrapper/
```


Before running **Muscle.sh** file, change two configuration files in **wrapper** directory: **config_file_preprocess.R**, **config_file_model.R**, which contain aruments and 
hyperparameters for running Muscle.


- b. For **config_file_preprocess.R**, change **dir_data** and **dir_functions**. In case **parallel** does exist, one can set **GNU=TRUE**. Moreover, if multiple servers are available for GNU 
parallel, one can set ssh argument such as **ssh='server01,server02,server03'**. Note that **ssh=NULL** should be used when **parallel** does not exist. In case the user runs into memory issue when running Muscle, we recommend to set **debias=FALSE**. Also make sure that you have set **sizefile='mm10.chrom.sizes'**. Li2019 data requires mm10 chromosome size file.



```
#number of chromosomes (23(Human) or 20(Mouse))
chr_num=20


#directory of the data
dir_data="{Muscle directory}/data/Liu2021"

#directory of the functions
dir_functions="{Muscle directory}/code/functions"


#Initial maximum rank of SVD of HiC
exploration_rank=150



#Ranks for each data 
#( 0 (default) : it means to choose rank based on the screeplot of SVD, e.g., Rank_HiC=0 means that the rank for Hi-C data is chosen based on SVD of matricized Hi-C.)
#( R : it means to set the rank as R, e.g., Rank_HiC=30 means that the rank for Hi-C data is 30. R is nonzero in this case.)

Rank_HiC=40
Rank_mCG=30
Rank_mCH=35



#Do you want debiasing? (Yes: TRUE, No: FALSE)
debias=TRUE

#Replace only zero entries with impuation (Yes: TRUE, No: FALSE)
only_zero_entries=FALSE


#If GNU parllel exists, type TRUE. Otherwise, FALSE. 
GNU=FALSE


#server names for gnu parallel. 
#If you are not using multiple servers for GNU parallel, leave it as ssh=NULL
ssh=NULL

#If multiple servers can be used, list them with comma without space. e.g., 'server01,server02'
#ssh='server01,server02,server03'


#chromosome size file name within the data directory.
#sizefile='mm9.chrom.sizes'
sizefile='mm10.chrom.sizes'
#sizefile='hg19.chrom.sizes'




#binsize determines the resolution of the data (default=1000000)
binsize=1000000
```




- c. For **config_file_model.R**, change **dir_data**,**dir_functions**, **dir_out**. Similar to **config_file_preprocess.R** file, in case **parallel** exists, one can set **GNU=TRUE**. Moreover, if 
multiple servers are available for GNU parallel, one can set ssh argument such as **ssh='server01,server02,server03'**. Note that **ssh=NULL** should be used when **parallel** 
does not exist.

It is also important to note that **modality="ALL"** should be used for the Liu2021 data, since it contains all modalities.



```
#Directory of data: The directory should contain hic_df.qs and chrom.sizes file.
dir_data="{Muscle directory}/data/Liu2021"

#Directory of functions
dir_functions="{Muscle directory}/code/functions"

#Directory where Muscle output goes into

dir_out="{Muscle directory}/results/Liu2021"


#Initial maximum rank of Methylation SVD
exploration_rank=150

#Modality of the tensors. #(only 3 choices available : "All", or "HiC", or "HiC+CG")

modality="All" #When all Hi-C, mCG, mCH are analyzed
#modality="HiC" #When only Hi-C is analyzed
#modality="HiC+CG" #when only Hi-C and mCG are analyzed



#Ranks for each data 
#( 0 (default) : it means to choose rank based on the screeplot of SVD, e.g., Rank_HiC=0 means that the rank for Hi-C data is chosen based on SVD of Hi-C.)
#( R : it means to set the rank as R, e.g., Rank_HiC=30 means that the rank for Hi-C data is 30. R is nonzero in this case.)

Rank_HiC=40
Rank_mCG=30
Rank_mCH=35



# If bulk TAD information exists, set it as TRUE. Otherwise, FALSE
#Bulk_exist=TRUE
Bulk_exist=FALSE

#If GNU parllel exists, type TRUE. Otherwise, FALSE. 
#GNU=TRUE
GNU=FALSE

#tolerance level for each rank 1 update 
tol=0.00001


#maximum number of iterations for each rank 1 update
maxiter=10

#server names for gnu parallel. 
#If you are not using multiple servers for GNU parallel, leave it as ssh=NULL
ssh=NULL

#If multiple servers can be used, list them with comma without space. e.g., 'server01,server02'
#ssh='server01,server02,server03'
```




- d. Now, run Muscle as below in terminal. Note that the directory should be **/{Muscle directory}/code/wrapper**.




```
bash Muscle.sh
```



- e. After running Muscle one could choose ranks of scHi-C tensors, mCG, or mCH methylation matrices, if the corresponding **Rank** value is chosen as 0 in the configuration files. Type the rank and hit enter. Muscle provides eigen value trace plots 'svd_plot.pdf', 'svd_mCG_plot.pdf' ,and 'svd_mCH_plot.pdf', consequetively. We recommend to choose rank for each data as the elbow point of the plot. For our analysis, we used R=40 for scHi-C, R=30 for mCG methylation matrix, and R=35 for mCH methylation matrix. The queries will be as below in the terminal.


```
Please specify the rank value based on the singular value 'svd_plot.pdf' and hit enter (skipping will give rank=30) : 40

Please specify the mCG matrix rank value based on the singular value 'svd_mCG_plot.pdf' and hit enter (skipping will give rank=30) : 30

Please specify the mCH matrix rank value based on the singular value 'svd_mCH_plot.pdf' and hit enter (skipping will give rank=30) : 35

```




### 3. Data description

This section gives a brief overview of the example data. The data is in the directory **/{Muscle directory}/data/Liu2021**.




```
hic_df<-qs::qread('hic_df.qs')
head(hic_df)
```

![hic_df_head](https://github.com/kp223/Muscle/blob/main/figures/hic_df_head.jpg)



**hic_df.qs** file is a huge long form table that contains the scHi-C data throughout all cells and chromosomes. Note that the file should have column names 'chrom', 'binA', 'binB', 'cell', 'count' as above. Also note that 'chrom' column contains chromosome information, each entry of 'binA' column is one genomic locus that has physical contact with the other locus 'binB', 'cell' column represents the cell information, and 'count' represents the physical contact level between 'binA' and 'binB'. The **hic_df.qs** file will be eventually transformed into tensors through Muscle processing algorithm.



```
data_methyl_CG<-qs::qread('data_methyl_CG.qs')
head(data_methyl_CG)
```

![hic_df_head](https://github.com/kp223/Muscle/blob/main/figures/data_methyl_CG_head.jpg)

**data_methyl_CG.qs** is a mCG methylation matrix which is of size 'across all chromosome loci $\times$ cells'. Hence, each $(i,j)$ entry of the matrix denotes mCG DNA methylation level at locus $i$ and cell $j$.


```
data_methyl_CH<-qs::qread('data_methyl_CH.qs')
head(data_methyl_CH)
```

![hic_df_head](https://github.com/kp223/Muscle/blob/main/figures/data_methyl_CH_head.jpg)


**data_methyl_CH.qs** is a mCH methylation matrix which is of size 'across all chromosome loci $\times$ cells'. Hence, each $(i,j)$ entry of the matrix denotes mCH DNA methylation level at locus $i$ and cell $j$.




### 4. Result visualization


Open R and load required packages for UMAP plotting of Muscle result. Note that **cell_type** contains cell type information for visualization.

```
library("RColorBrewer")
library(umap)
library(dplyr)
library(ggplot2)
library(qs)
options(scipen = 4)
cell_type=readRDS('{Muscle directory}/figures/cell_type_Liu.rds')
```




The R codes below obtains two UMAP coordinates of the cell loading vectors, which is contained in the Muscle result object **Muscle_result**. 

Notice that the object **Muscle_result** contains parameter estimates for all chromosomes: loci loadings (A,B) and cell loading (C). Since the cell loading is the same for all chromosomes and data moadalities, we can simply use the first chromosome's cell loading (C) as the embedding object.

```
colourCount = length(unique(cell_type[,2]))
getPalette = colorRampPalette(brewer.pal(12, "Paired"))
color_sch=getPalette(colourCount)
color_sch[5]="black"
color_sch[4]='red'


dir_out='{Muscle directory}/results/Liu2021/'

Muscle_result=readRDS(paste0(dir_out,'HiC_result_final__rank35.rds'))

embeddings=(Muscle_result[[1]]$C)
rownames(embeddings)=cell_type[,1]
 
set.seed(1)
tmp= umap(embeddings)$layout
tmp = data.frame(tmp)
colnames(tmp) = c("X1", "X2")
Muscle_all<-ggplot(tmp, aes(x = X1, y = X2))+ labs(color = "Cell Type")  + ylab("UMAP 2") +
        xlab("UMAP 1") + theme_bw(base_size = 15)+
scale_color_manual(values=color_sch) + 
guides(colour = guide_legend(override.aes = list(size = 3)))+ geom_point(aes(color = cell_type[,2]),size=0.1)+
ggtitle("UMAP Cell loading (Muscle, All data)")
print(Muscle_all)

```

![Muscle_UMAP_example](https://github.com/kp223/Muscle/blob/main/figures/Muscle_UMAP_example.jpg)


