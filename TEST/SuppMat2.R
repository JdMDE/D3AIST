#| label: supmat1

pacman::p_load(spatstat,igraph,combinat,parallel)
source("functions_srt.R")


#| label: supmat2
#| eval: true
PrependPath="/home/RAID5/SP_TRANS/FINAL_BMC_AREAS"
PrependPath=paste0(PrependPath,"/P")
for(i in c(1,2,5)){
    switch(as.character(i), 
           "1" = {areasn = c("c","e")},
           "2" = {areasn = c("d","f")},
           "5" = {areasn = c("h")}
           ) 
    for(j in areasn){
        cat("Case ",i," Area ",j,"\n")
        dirbase = paste0(PrependPath,i,"/C",i,"_Area",j,"/")
        x = do.ppp(dirbase=dirbase,case=i,ff=1,min.n = 10)
        save(x,file=paste0("./data/local/x_l_case_",i,"_area_",j,"_ff_",1,
                           ".rda"))
    }
}


#| label: supmat3
#| eval: true

detectCores()
rvalues = seq(0,152,2)
ff = 1
for(i in c(1,2,5)){
    switch(as.character(i),
           "1" = {areasn = c("c","e")},
           "2" = {areasn = c("d","f")},
           "5" = {areasn = c("h")}
           )
    for(j in areasn){
        cat("Case ",i," Area ",j,"\n")
        file_x = paste0("./data/local/x_l_case_",i,"_area_",j,"_ff_",1,".rda")
        load(file_x)
        sel = which(!is.na(x))
        pairs1 = t(combn(sel,2))
        x1 = x[sel]
        X = do.call(superimpose, x1)
        pairs11 =  t(combn(length(sel),2))
        kc.l  = mclapply(1:nrow(pairs11),function(k){
           ## cat("k ",k,"\n")
            Kcross(X,i=levels(marks(X))[pairs11[k,1]],
                   j=levels(marks(X))[pairs11[k,2]],r=rvalues,
                   correction="border")
        })
        Lc.l  = mclapply(1:nrow(pairs11),function(k){
            ## cat("k ",k,"\n")
            Lcross(X,i=levels(marks(X))[pairs11[k,1]],
                   j=levels(marks(X))[pairs11[k,2]],r=rvalues,
                   correction="border")
        })
        pcf.l = mclapply(1:nrow(pairs11),function(k){
            ## cat("k ",k,"\n")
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
        save(kc,file=paste0("./results/local/kc_l_",i,"_ff_",ff,"_area_",j,
                            ".rda"))
        save(Lc,file=paste0("./results/local/Lc_l_",i,"_ff_",ff,"_area_",j,
                            ".rda"))
        save(pcf,file=paste0("./results/local/pcf_l_",i,"_ff_",ff,"_area_",j,
                             ".rda"))
    }
}


#| label: supmat4
#| eval: true

ff = 1
for(desc in c("kc","Lc","pcf")){
    for(i in c(1,2,5)){
        switch(as.character(i),
               "1" = {areasn = c("c","e")},
               "2" = {areasn = c("d","f")},
               "5" = {areasn = c("h")}
               )
       for(j in areasn){
            cat("Case ",i," Area ",j,"\n")
            file_desc = paste0("./results/local/",desc,"_l_",i,"_ff_",ff,"_area_",j,".rda")
            load(file_desc)
             switch(desc,
               "kc" = {sig = oneRow(x=kc,method="all")},
               "Lc" = {sig = oneRow(x=Lc,method="all")},
               "pcf" = {sig = oneRow(x=pcf,method="all")}
               )
            file_sig = paste0("./results/local/sig_",desc,"_l_",i,"_ff_",ff,"_area_",j,".rda")
            save(sig,file=file_sig)
        }
    }
}



## side  
ff = 1
for(desc in c("kc","Lc","pcf")){
    for(i in c(1,2,5)){
        switch(as.character(i),
               "1" = {areasn = c("c","e")},
               "2" = {areasn = c("d","f")},
               "5" = {areasn = c("h")}
               )
        for(j in areasn){
            cat("Case ",i," fraction ", ff," area ",j,"\n")
            file_desc = paste0("./results/local/",desc,"_l_",i,"_ff_",ff,"_area_",j,".rda")
            file_sig = paste0("./results/local/sig_",desc,"_l_",i,"_ff_",ff,"_area_",j,".rda")
            load(file_desc)
            load(file_sig)
            switch(desc,
                   "kc" = {side_out = oneRowSide(x=kc,sig=sig)},
                   "Lc" = {side_out = oneRowSide(x=Lc,sig=sig)},
                   "pcf" = {side_out = oneRowSide(x=pcf,sig=sig)}
                   )
            file_sig_side = paste0("./results/local/sig_side_",desc,"_l_",i,"_ff_",ff,"_area_",j,".rda")
            side=side_out$side
            save(side,file=file_sig_side)
        }
    }
}
 


#| label: supmat5
#| eval: true

genes = read.csv("GSE280314_gene_panel.csv",header=TRUE,sep="\t")
ensembl = genes$id[1:100]
hgnc_symbol  = genes$name[1:100]
save(ensembl,hgnc_symbol,file="annotation.rda")


#| label: supmat6
#| eval: true

ff = 1
for(desc in c("kc","Lc")){
    for(i in c(1,2,5)){
        switch(as.character(i), 
               "1" = {areasn = c("c","e")},
               "2" = {areasn = c("d","f")},
               "5" = {areasn = c("h")}
               ) 
        for(j in areasn){
            cat("desc ",desc,"Case ",i," Area ",j,"\n")
            file_x = paste0("./data/local/x_l_case_",i,"_area_",j,"_ff_",1,".rda")
            file_sig = paste0("./results/local/sig_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                              ".rda")
            file_sig_side = paste0("./results/local/sig_side_",desc,"_l_",i,"_ff_",ff,
                                   "_area_",j,".rda")
            file_annotation = "annotation.rda"
            g = do_graph(file_x,file_sig,file_sig_side,file_annotation)
            file_plot=paste0("./figures/local/graph_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                             ".png")
            png(file_plot)
            plot(g)
            dev.off()
            file_graph = paste0("./figures/local/graph_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                            ".graph")
            save(g,file=file_graph)
            metag = data.frame(V1 = E(g)$label1,V2 =  E(g)$label2,width = E(g)$width,
                                   out = factor(E(g)$out,levels=1:2,labels=c("low","up")))
            file_metag = paste0("./figures/local/metagraph_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                                    ".csv")
            write.csv(metag,file=file_metag)
        }
    }
}



#| label: supmat7
#| eval: true

ff = 1
file_annotation ="annotation.rda"
load(file_annotation)
df_all = NULL
for(desc in c("kc","Lc")){
    for(i in c(1,2,5)){
        switch(as.character(i), 
               "1" = {areasn = c("c","e")},
               "2" = {areasn = c("d","f")},
               "5" = {areasn = c("h")}
               ) 
        for(j in areasn){
            cat("desc ",desc,"Case ",i," Area ",j,"\n")
            file_x = paste0("./data/local/x_l_case_",i,"_area_",j,"_ff_",1,".rda")
            load(file_x)
            sel = which(!is.na(x))
            pairs1 = t(combn(sel,2))
            file_sig = paste0("./results/local/sig_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                              ".rda")
            load(file_sig)
            pairs1 = pairs1[sig,]
            sel1 = sort(unique(c(pairs1[,1],pairs1[,2])))
            file_sig_side = paste0("./results/local/sig_side_",desc,"_l_",i,"_ff_",ff,
                                   "_area_",j,".rda")
            load(file_sig_side)
            file_range =paste0("./results/local/ranges_",desc,"_l_",i,"_ff_",ff,"_area_",j,
                             ".csv")
            df = data.frame(desc= rep(desc,nrow(pairs1)),
                            case = rep(i,nrow(pairs1)),
                            window = rep(j,nrow(pairs1)),
                            gene1 = hgnc_symbol[pairs1[,1]],
                            gene2 = hgnc_symbol[pairs1[,2]],
                            lower = apply(side,1,function(u) min(which(u !=0))),
                            upper = apply(side,1,function(u) max(which(u !=0))))
            df_all = rbind(df_all,df)
            save(df,file = file_range)
        }
    }
}
save(df_all,file = "./results/local/df_all.rda")


