"""Optional packages. Engines are selected by name, never client-supplied code."""
import csv
from importlib.metadata import version
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import numpy as np
from scipy import sparse
from backend.omics_probe import Invalid,require


def run_r(root,script,package):
    exe = os.environ.get('BIOHARNESS_RSCRIPT') or shutil.which('Rscript')
    require(exe and Path(exe).is_absolute() and Path(exe).is_file(),
            f'未找到 Rscript。请安装 R 与 {package}，设置 BIOHARNESS_RSCRIPT 后重启服务。')
    path = root/'analysis.R'
    path.write_text(script+f'\nwriteLines(as.character(packageVersion("{package}")), "version.txt")\n',encoding='utf8')
    try:
        subprocess.run([str(exe),'--vanilla',str(path)],cwd=root,check=True,timeout=100,
                       creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    except (OSError,subprocess.SubprocessError):
        raise Invalid(f'R 未能完成 {package} 计算。请核对包版本、输入及运行时间，限时 100 秒。') from None
    return package+' '+(root/'version.txt').read_text().strip()


def wnn(u,v,k,engine):
    from sklearn.manifold import spectral_embedding
    if engine=='seurat':
        from scipy.io import mmread
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            np.savetxt(root/'rna.txt',u)
            np.savetxt(root/'other.txt',v)
            (root/'k.txt').write_text(str(k))
            label=run_r(root,SEURAT,'Seurat')
            graph=sparse.csr_matrix(mmread(root/'graph.mtx'))
    else:
        try:
            import anndata as ad
            import muon as mu
            import scanpy as sc
            mods={}
            for key,x in [('rna',u),('partner',v)]:
                part=ad.AnnData(x.astype('float32'))
                part.var_names=[key+str(i) for i in range(x.shape[1])]
                sc.pp.neighbors(part,n_neighbors=k,use_rep='X',random_state=42)
                mods[key]=part
            data=mu.MuData(mods)
            mu.pp.neighbors(data,n_neighbors=k,n_bandwidth_neighbors=min(20,len(u)-2),
                            n_multineighbors=min(200,len(u)-2),random_state=42)
            graph=data.obsp['connectivities']
            label='Muon '+version('muon')
        except Exception:
            raise Invalid('Muon WNN 未完成，请核对 muon、scanpy 与 numba 环境及各模态的变异。') from None
    graph=graph.maximum(graph.T)
    require(graph.shape==(len(u),len(u)) and np.isfinite(graph.data).all() and graph.nnz>0,
            'WNN 图为空或包含非有限值。')
    require(sparse.csgraph.connected_components(graph,directed=False,return_labels=False)==1,
            'WNN 图存在多个连通分量。请核实各群和邻居数，暂不绘制联合谱投影。')
    return spectral_embedding(graph,n_components=2,random_state=42),label


def totalvi(a,b,epochs):
    try:
        import scvi
        import anndata as ad
        scvi.settings.seed=42
        obj=ad.AnnData(a[:,a.getnnz(axis=0)>0].astype('float32'))
        obj.obsm['protein']=b[:,b.getnnz(axis=0)>0].toarray().astype('float32')
        scvi.model.TOTALVI.setup_anndata(obj,protein_expression_obsm_key='protein')
        model=scvi.model.TOTALVI(obj)
        with tempfile.TemporaryDirectory() as folder:
            model.train(max_epochs=epochs,accelerator='cpu',devices=1,early_stopping=False,
                        enable_progress_bar=False,default_root_dir=folder)
            return model.get_latent_representation(), 'scvi-tools '+version('scvi-tools')
    except Exception:
        raise Invalid('totalVI 未完成，请核对 scvi-tools 及 PyTorch、输入计数与 CPU 可用内存。') from None


def squidpy(points,k):
    try:
        import anndata as ad
        import squidpy as sq
        obj=ad.AnnData(np.zeros((len(points),1)))
        obj.obsm['spatial']=points
        if hasattr(sq.gr,'spatial_neighbors_knn'):
            sq.gr.spatial_neighbors_knn(obj,n_neighs=k)
        else:
            sq.gr.spatial_neighbors(obj,n_neighs=k,coord_type='generic')
        graph=obj.obsp['spatial_distances'].tocsr()
        graph.eliminate_zeros()
        if not (np.diff(graph.indptr)==k).all():
            raise ValueError()
        order=np.argsort(graph.data.reshape(-1,k),axis=1)
        return np.take_along_axis(graph.indices.reshape(-1,k),order,axis=1),'Squidpy '+version('squidpy')
    except Exception:
        raise Invalid('Squidpy 计算未完成，请核对 squidpy、anndata 和邻域参数。') from None


def msstats(header,rows):
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        levels,ids={},{}
        with (root/'input.csv').open('w',newline='',encoding='utf8') as stream:
            writer=csv.writer(stream)
            writer.writerow(header)
            for row in rows:
                row[6]=levels.setdefault(row[6],'AB'[len(levels)] if len(levels)<2 else None)
                row[0]=ids.setdefault(row[0],f'P{len(ids)+1}')
                writer.writerow(row)
        label=run_r(root,MSSTATS,'MSstats')
        keys={v:k for k,v in ids.items()}
        results=[]
        with (root/'out.csv').open(encoding='utf8') as stream:
            for row in csv.DictReader(stream):
                results.append([keys[row['Protein']],float(row['log2FC']),float(row['pvalue'])])
        return results,label


SEURAT = """
library(Seurat)
set.seed(42)
a <- as.matrix(read.table("rna.txt"))
b <- as.matrix(read.table("other.txt"))
k <- scan("k.txt",quiet=TRUE)
id <- paste0("obs",seq_len(nrow(a)))
rownames(a) <- rownames(b) <- id
colnames(a) <- paste0("PC_",seq_len(ncol(a)))
colnames(b) <- paste0("ALT_",seq_len(ncol(b)))
# Only the submitted low-dimensional coordinates enter WNN.
obj <- CreateSeuratObject(CreateAssayObject(data=t(a)))
obj[["ALT"]] <- CreateAssayObject(data=t(b))
obj[["pca"]] <- CreateDimReducObject(embeddings=a,key="PC_",assay="RNA")
obj[["alt"]] <- CreateDimReducObject(embeddings=b,key="ALT_",assay="ALT")
obj <- FindMultiModalNeighbors(obj,reduction.list=list("pca","alt"),
    dims.list=list(seq_len(ncol(a)),seq_len(ncol(b))),k.nn=k,knn.range=min(floor(nrow(a)/2),200),
    modality.weight.name=c("RNA.weight","alt.weight"),verbose=FALSE)
Matrix::writeMM(as(obj[["wknn"]],"CsparseMatrix"),"graph.mtx")
"""

MSSTATS = """
library(MSstats)
d <- read.csv("input.csv",na.strings=c("","NA"),stringsAsFactors=FALSE,check.names=FALSE)
s <- dataProcess(d,logTrans=2,normalization="equalizeMedians",featureSubset="all",
                 summaryMethod="TMP",MBimpute=FALSE,use_log_file=FALSE)
contrast <- matrix(c(-1,1),nrow=1,dimnames=list("B-A",c("A","B")))
result <- groupComparison(contrast.matrix=contrast,data=s,save_fitted_models=FALSE,use_log_file=FALSE)$ComparisonResult
ok <- is.finite(result$pvalue)&is.finite(result$log2FC)&(is.na(result$issue)|result$issue=="")
write.csv(result[ok,c("Protein","log2FC","pvalue")],"out.csv",row.names=FALSE)
"""

