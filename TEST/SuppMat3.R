#| label: supmat1

pacman::p_load(spatstat,igraph,combinat,parallel,org.Hs.eg.db,ggplot2)
source("functions_srt.R")


#| label: supmat2
#| eval: true
PrependPath="/home/RAID5/SP_TRANS/FINAL_BMC_AREAS"
PrependPath=paste0(PrependPath,"/P")
cat("Case 6 Area a\n")
dirbase = paste0(PrependPath,6,"/C6_Areaa/")
x = do.ppp(dirbase=dirbase,case=6,ff=1,min.n = 10)
save(x,file="./data/RES_PANC/x.rda")

#| label: supmat3
#| eval: true

detectCores()
rvalues = seq(0,152,2)
ff = 1
file_x = "./data/RES_PANC/x.rda"
load(file_x)
sel = which(!is.na(x))
pairs1 = t(combn(sel,2))
x1 = x[sel]
X = do.call(superimpose, x1)
pairs11 =  t(combn(length(sel),2))
kc.l  = mclapply(1:nrow(pairs11),function(k){
    Kcross(X,i=levels(marks(X))[pairs11[k,1]],
           j=levels(marks(X))[pairs11[k,2]],r=rvalues,
           correction="border")
})
Lc.l  = mclapply(1:nrow(pairs11),function(k){
    Lcross(X,i=levels(marks(X))[pairs11[k,1]],
           j=levels(marks(X))[pairs11[k,2]],r=rvalues,
           correction="border")
})
pcf.l = mclapply(1:nrow(pairs11),function(k){
    pcfcross(X,i=levels(marks(X))[pairs11[k,1]],
             j=levels(marks(X))[pairs11[k,2]],r=rvalues,
             correction="iso")
})

kc = matrix(unlist(lapply(kc.l,function(x) x$border)),
            ncol=length(rvalues),byrow=TRUE)
Lc = matrix(unlist(lapply(Lc.l,function(x) x$border)),
            ncol=length(rvalues),byrow=TRUE)
pcf = matrix(unlist(lapply(pcf.l,function(x) x$iso)),
             ncol=length(rvalues),byrow=TRUE)

save(kc,file=paste0("./results/RES_PANC/kc_ff_",ff,".rda"))
save(Lc,file=paste0("./results/RES_PANC/Lc_ff_",ff,".rda"))
save(pcf,file=paste0("./results/RES_PANC/pcf_ff_",ff,".rda"))


#| label: supmat4
#| eval: true

ff = 1
for(desc in c("kc","Lc","pcf")){
    file_desc = paste0("./results/RES_PANC/",desc,"_ff_",ff,".rda")
           load(file_desc)
    switch(desc,
           "kc" = {sig = oneRow(x=kc,method="all")},
           "Lc" = {sig = oneRow(x=Lc,method="all")},
           "pcf" = {sig = oneRow(x=pcf,method="all")}
           )
            file_sig = paste0("./results/RES_PANC/sig_",desc,"_ff_",ff,".rda")
            save(sig,file=file_sig)
}




## side  
ff = 1
for(desc in c("kc","Lc","pcf")){
    file_desc = paste0("./results/RES_PANC/",desc,"_ff_",ff,".rda")
    file_sig = paste0("./results/RES_PANC/sig_",desc,"_ff_",ff,".rda")
    load(file_desc)
    load(file_sig)
    switch(desc,
           "kc" = {side_out = oneRowSide(x=kc,sig=sig)},
           "Lc" = {side_out = oneRowSide(x=Lc,sig=sig)},
           "pcf" = {side_out = oneRowSide(x=pcf,sig=sig)}
           )
    file_sig_side = paste0("./results/RES_PANC/sig_side_",desc,"_ff_",ff,".rda")
    side = side_out$side
    save(side,file=file_sig_side)
}


#| label: supmat5
#| eval: true

genes = read.csv("./GSE267680_gene_panel.csv",header=TRUE,sep='\t')
ensembl = genes$id[1:100]

a = AnnotationDbi::select(org.Hs.eg.db,
                          keys=ensembl,
                          columns="SYMBOL",
                          keytype="ENSEMBL")
hgnc_symbol  = a$SYMBOL
save(ensembl,hgnc_symbol,file="./results/RES_PANC/annotation.rda")


#| label: supmat6
#| eval: true
ff = 1
for(desc in c("kc","Lc","pcf")){
    file_x = "./data/RES_PANC/x.rda"
    file_sig = paste0("./results/RES_PANC/sig_",desc,"_ff_",ff,".rda")
    file_sig_side = paste0("./results/RES_PANC/sig_side_",desc,"_ff_",ff,".rda")
    file_annotation = "./results/RES_PANC/annotation.rda"
    g = do_graph(file_x,file_sig,file_sig_side,file_annotation)
    file_plot=paste0("./figures/RES_PANC/graph_",desc,"_ff_",ff,".png")
    png(file_plot)
    plot(g)
    dev.off()
    file_graph = paste0("./figures/RES_PANC/graph_",desc,"_ff_",ff,".graph")
    save(g,file=file_graph)
    metag = data.frame(V1 = E(g)$label1,V2 =  E(g)$label2,width = E(g)$width,
                       out = factor(E(g)$out,levels=1:2,labels=c("low","up")))
    file_metag = paste0("./figures/RES_PANC/metagraph_",desc,"_ff_",ff,".csv")
    write.csv(metag,file=file_metag)
}



