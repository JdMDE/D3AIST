#' Testing each row against the others
#' @param x Matrix with a function per row
#' @param method Testing procedure
#' @param B Number of bootstrap resamples
oneRow = function(x,method=c("all","bootstrap"),B=NULL){
    parallel::detectCores()
    if(method == "all"){
        sig = NULL
        sig = unlist(sapply(1:nrow(x),function(k){
            env = apply(x[-k,],2,range,na.rm=TRUE)
            if(any(x[k,] < env[1,] | x[k,] > env[2,],na.rm=TRUE))
                sig = c(sig,k)}))
    }
    if(method == "bootstrap"){
        sig = NULL
        rows = 1:nrow(x)
        sig = unlist(sapply(1:nrow(x),function(k){
            sel = sample(rows[-k],B,replace=TRUE)
            env = apply(x[sel,],2,range,na.rm=TRUE)
            if(any(x[k,] < env[1,] | x[k,] > env[2,],na.rm=TRUE))
                sig = c(sig,k)}))
    }
    sig
}

#' Testing the direction of the test
#' @param x Matrix with a function per row
#' @param sig Significant associations previously calculated
#' @param pairs_sel Pairs evaluated
#' @param do.test Should the test be performed?
#' @param nsim Number of random shifts
#'  
oneRowSide = function(x,sig,pairs_sel=NULL,do.test=FALSE,nsim=100){
    
    side = matrix(0,nrow=length(sig),ncol=ncol(x))
        for(k in 1:length(sig)){
            env = apply(x[-sig[k],],2,range,na.rm=TRUE)
            side[k,which(x[sig[k],] < env[1,])] = -1
            side[k,which(x[sig[k],] > env[2,])] = 1
        }
    type = NULL
    for(i in c(-1,1))   type = cbind(type,apply(side,1,function(x) sum(x == i)))
    out = rep(NA,nrow(type))
    for(k in 1:nrow(type)){
        if(type[k,1] >0 & type[k,2] >0) out[k] = 3 # up and low
        if(type[k,1] >0 & type[k,2] ==0)  out[k] = 1 ## low
        if(type[k,1] == 0 & type[k,2] > 0)  out[k] = 2 ## up
    }
    out_length = apply(type,1,sum)/ncol(side)
  
    list(side=side,out_length=out_length)
}

#' Testing the direction of the test
#' @param x Matrix with a function per row
#' @param sig Significant associations previously calculated
#' @param pairs_sel Pairs evaluated
#' @param nsim Number of random shifts
#' @param radius Radius of the circle 
#'  
oneRowTest = function(x,sig,pairs_sel=NULL,nsim=100,radius){
    significant_pairs = NULL
    for(k in sig){
        E = envelope(x,Kcross, nsim=nsim,
                     i=levels(marks(x))[pairs1[k,1]],
                     j=levels(marks(x))[pairs1[k,2]],
                     verbose=FALSE,
                     simulate=expression(rshift(x, radius=radius)))
        if(any(E$obs < E$lo | E$obs > E$hi)*1){
            out.lo = sum(E$obs < E$lo)/length(E$obs)
            out.up = sum(E$obs > E$hi)/length(E$obs)
            significant_pairs = rbind(significant_pairs,c(k,pairs_sel[k,1],pairs_sel[k,2],out.lo,out.up))
        }
    }
    significant_pairs
}


#' A multitype point point is made from datasets
#' @param namebase  All path to the files where are the events
#' @param ff Fraction of the points to be used
#' @param type Celular type
#' @param min.n Minimum number of points
#' @param num.genes Number of genes to be analyzed (100 or 423)
#' @export
do.ppp = function(dirbase,case,ff=0.02,type=NULL,min.n = NULL,num.genes=100){
    namebase = paste0("Case",case,"_")
    cases = paste0(c(paste0("00",0:9),paste0("0",10:99)),".csv")
    if(num.genes >100)
        cases = paste0(c(paste0("00",0:9),paste0("0",10:99),100:(num.genes-1)),".csv")
    casesn = paste0(dirbase,namebase,cases)
    x = vector("list",num.genes)
    for(i in 1:num.genes){
        names(x)[i] = paste0("x",i)
        x[[i]] = NA
        if(file.exists(casesn[i])){
            u = read.csv(casesn[i],header=TRUE,sep=",")
            if(!is.null(type)) u = u[u[,5] == type,]
            if(ff < 1){
                n = round(nrow(u)*ff)
                sel = sample(nrow(u),n)
            }
            if(ff > .99){
                n = nrow(u)
                sel = 1:nrow(u)
            }
            xlimits = range(u[sel,1])
            ylimits = range(u[sel,2])
            if(nrow(u) > min.n)
                x[[i]] =  ppp(u[sel,1], u[sel,2],xlimits,ylimits)
            else
                x[[i]] = NA
        }
    }
    x
}

#' Graph showing important associations
#' @description
#' Graph showing important associations
#' @param file_x File name with the multitype point pattern
#' @param file_sig File names with the vector with the important pairs
#' @param file_sig_side File names with the matrix where each row shows the
#' @param file_annotation File name with the annotation file
#'  
do_graph = function(file_x,file_sig,file_sig_side,file_annotation){
    load(file_annotation)
    load(file_x)
    sel = which(!is.na(x))
    pairs1 = t(combn(sel,2))
    load(file_sig)
    pairs1 = pairs1[sig,]
    sel1 = sort(unique(c(pairs1[,1],pairs1[,2])))
    n = matrix(0,nrow=length(sel1),ncol=length(sel1))
    rownames(n) = sel1
    colnames(n) = sel1
    for(k in 1:length(sig))
        n[rownames(n) == pairs1[k,1],colnames(n) == pairs1[k,2]] = 1

    load(file_sig_side)
    type = NULL
    for(i in c(-1,1))
        type = cbind(type,apply(side,1,function(x) sum(x == i)))

    out = rep(NA,nrow(type))
    for(k in 1:nrow(type)){
        if(type[k,1] >0 & type[k,2] >0) out[k] = 3 # up and low
        if(type[k,1] >0 & type[k,2] ==0)  out[k] = 1 ## low
        if(type[k,1] == 0 & type[k,2] > 0)  out[k] = 2 ## up
    }
    out_length = 10*apply(type,1,sum)/ncol(side)
     
    g = graph_from_adjacency_matrix(
        adjmatrix = n,
        mode = "max",
        weighted = NULL,
        diag = TRUE,
        )

    pairs1_hgnc_symbol = NULL
    for(k in 1:nrow(pairs1))
        pairs1_hgnc_symbol = rbind(pairs1_hgnc_symbol,
            c(hgnc_symbol[pairs1[k,1]],hgnc_symbol[pairs1[k,2]]))
    
    V(g)$label =  hgnc_symbol[sel1]
    V(g)$label.cex = 1
    E(g)$label1 = pairs1_hgnc_symbol[,1]
    E(g)$label2 = pairs1_hgnc_symbol[,2]
    E(g)$width  =  out_length
    E(g)$out = out
    E(g)$color[E(g)$out == 1] = "red"
    E(g)$color[E(g)$out == 2] = "black"
    E(g)$color[E(g)$out == 3] = "blue"
    g
}


#' Envelopes
#' @description
#' Given three matrices  and a pair of genes the envelope of the rest of pairs
#' is evaluated
#' @param file_x
#' @param file_sig
#' @param file_desc
#' @param desc Descriptive used 
#' @param genes Pair of genes 
#' @param file_annotation Annotation file
#' @param file_env Envelope file
#' @export 
do_env= function(file_x,file_sig,file_desc,desc,genes,file_annotation,
                 file_env){
    load(file_x)
    sel = which(!is.na(x)) 
    pairs1 = t(combn(sel,2))
    x1 = x[sel]
    pairs11 =  t(combn(length(sel),2))
    load(file_sig)
    load(file_desc)
    switch(desc,
           "kc" = {
               xd = kc
           },
           "Lc" = {
               xd = Lc
           },
          "pcf" = {
               xd = pcf
           })
    load(file_annotation)
    pair0 = range(which(hgnc_symbol == genes[1]),which(hgnc_symbol == genes[2]))
    row0 = which(pairs1[,1] == pair0[1] & pairs1[,2] == pair0[2] )
    df = data.frame(x0 = 1:ncol(xd),y0=xd[row0,],low0 = apply(xd[-row0,],2,min),
                    up0 = apply(xd[-row0,],2,max))
    df = na.omit(df)
        p = ggplot(df,aes(x=x0,y=y0)) + geom_line() +
            geom_ribbon(data=df, aes(x=x0, ymin=low0, ymax=up0),alpha=.2) + 
            xlab("distance") + ylab("Descriptive") 

    ggsave(file_env,p)
    p
}


#' Evaluates all the descriptives
#' @description
#' Given a multitype point process the cross descriptives corresponding to
#' \code{pairs_sel} are evaluated
#'  @param X Multitype point pattern
#' @param pairs_sel Selected pairs to be evaluated
#' @param descs Descriptives to be evaluated within
#' @param rvalues Values where the descriptive functions are evaluated
#' \code{c("Kcross","Lcross","pcfcross")}
#' 
do_desc = function(X,pairs_sel,descs=c("Kcross","Lcross","pcfcross"),
                   rvalues){
    
    parallel::detectCores()
    kc = Lc = pcf = NULL
    if(is.element("Kcross",descs)){
        kc.l  = mclapply(1:nrow(pairs_sel),function(k){
            ## cat("k ",k,"\n")
            Kcross(X,i=levels(marks(X))[pairs_sel[k,1]],
                   j=levels(marks(X))[pairs_sel[k,2]],r=rvalues,
                   correction="border")
        })
        kc = matrix(unlist(lapply(kc.l,function(x) x$border)),
                    ncol=length(rvalues),byrow=TRUE)
    }
    if(is.element("Lcross",descs)){
    Lc.l  = mclapply(1:nrow(pairs_sel),function(k){
            ## cat("k ",k,"\n")
            Lcross(X,i=levels(marks(X))[pairs_sel[k,1]],
                   j=levels(marks(X))[pairs_sel[k,2]],r=rvalues,
                   correction="border")
    })
    Lc = matrix(unlist(lapply(Lc.l,function(x) x$border)),
                ncol=length(rvalues),byrow=TRUE)
    }
    if(is.element("pcfcross",descs)){
        pcf.l = mclapply(1:nrow(pairs_sel),function(k){
            ## cat("k ",k,"\n")
            pcfcross(X,i=levels(marks(X))[pairs_sel[k,1]],
                     j=levels(marks(X))[pairs_sel[k,2]],r=rvalues,
                     correction="iso")
        })
         pcf = matrix(unlist(lapply(pcf.l,function(x) x$iso)),
                     ncol=length(rvalues),byrow=TRUE)
    }
    list(kc=kc,Lc=Lc,pcf=pcf)
}


#' pairs_to_rows
#' @description
#' For a given set of pairs, the rows in the matrix \code{pairs_to_eval}
#' is obtained
#' @param pairs_sig \code{Matrix} where each row corresponds to a pair
#' of dependent point processes
#' @param pairs_to_eval Matrix with the whole set of interactions to be evaluated
pairs_to_rows = function(pairs_sig,pairs_to_eval){
    rows_sig = sapply(1:nrow(pairs_sig),function(i)
        which(apply(pairs_to_eval,1,
                    function(u) all(u == pairs_sig[i,]))))
    rows_to_eval = 1:nrow(pairs_to_eval)
    list(rows_sig=rows_sig,rows_to_eval=rows_to_eval)
}

#' do_errors
#' @description
#' The errors (type I and type II) are evaluated
#' @param sig Rows of declared dependence by the method
#' @param rows_sig Rows of the true dependent point process
#' @param rows_to_eval Rows of all dependencies evaluated
do_errors = function(sig,rows_sig,rows_to_eval){
    FP = sum(is.element(sig,setdiff(rows_to_eval,rows_sig)))
    FN = sum(is.element(setdiff(rows_to_eval,rows_sig),rows_sig))
    type1 = FP / length(setdiff(rows_to_eval,rows_sig))
    type2 = FN / length(rows_sig)
    list(type1=type1,type2=type2)
}

## Models 

#' Model 1
#' @description
#' The models generated for the pairs
#' (\code{2*(1:(num.b/2))-1},\code{2*(1:(num.b/2))}
#' are linked pairs where the first point correspond to
#' a Poisson process with intensity lambda
#' @param num.genes Number of genes to be generated
#' @param num.b num.b Number of genes with some dependence
#' @param winbase Window where the point processes are generated
#' @param lambda Intensity of the Poisson point processes
#' @param radius The point processes at \code{ 2*(1:(num.b/2))} are random translations
#'  of the point patterns at \code{2*(1:(num.b/2))} where the translation is a uniform in the
#' disc centered at the origin
#' @param radius The radius where the translation vector is generated
#' 
rModel1 = function(num.genes,num.b,winbase,lambda,radius){
    x = vector("list",num.genes)
    for(i in 2*(1:(num.b/2))-1){
        x[[i]] = rpoispp(lambda=lambda,win=winbase)
        x[[i+1]] = rshift(x[[i]],radius=radius)
    }
    for(i in (num.b+1):num.genes)
        x[[i]] =  rpoispp(lambda=lambda,win=winbase)
    names(x) = 1:num.genes
    do.call(superimpose,x)
}


#' Model 2
#' @description
#' The models generated for the pairs
#' (\code{2*(1:(num.b/2))-1},\code{2*(1:(num.b/2))}
#' are sons and fathers of a Neyman-Scott process with Cauchy
#' cluster kernel
#' @param num.genes Number of genes to be generated
#' @param num.b num.b Number of genes with some dependence
#' @param winbase Window where the point processes are generated
#' @param kappa Intensity of the Poisson patterns giving the parents
#' @param mu Mean number of offsprings
#' @param scale 
rModel2 = function(num.genes,num.b,winbase,kappa,mu,scale){
    x = vector("list",num.genes)
    for(i in 2*(1:(num.b/2))-1){
        x[[i]] = rCauchy(kappa = kappa,scale = scale, mu=mu,
                         saveparents=TRUE,win=winbase)
        x[[i+1]] = x[[i+1]] = ppp(attr(x[[i]],"parents")$x,
                                  attr(x[[i]],"parents")$y,
                                  win=winbase)
    }
    for(i in (num.b+1):num.genes)
        x[[i]] =  rpoispp(lambda=kappa*mu,win=winbase)
    names(x) = 1:num.genes
    do.call(superimpose,x)
}



#' Model 3
#' @description
#' The models generated for the first \code{num.b}
#' point process is a  multitype hard core point process
#' @param num.genes Number of genes to be generated
#' @param num.b num.b Number of genes with some dependence
#' @param winbase Window where the point processes are generated
#' @param beta Intensities of the different point processes
#' @param hmin Minimum distance between pairs of different point processes

rModel3 = function(num.genes,num.b,winbase,beta,hmin){
    x = vector("list",num.genes)
    b = rep(beta,num.b)
    h = hmin* matrix(1,ncol=num.b,nrow=num.b)
    diag(h) = 0
    u = ragsMultiHard(b, h, ncycles=100)
    u1 = split(u)
    for(i in 1:num.b) x[[i]] = u1[[i]]
    for(i in (num.b+1):num.genes)
        x[[i]] = rpoispp(lambda=beta,win=winbase)
    names(x) = 1:num.genes
    do.call(superimpose,x)
}

#' Global analysis using K-cross function  
#' @description
#' A global analysis is performed
#' @param namebase Path to the files where the files with the point patterns
#' are saved including the name without the number
#' @param ff Fraction of the points to be used
#' @param min.n Minimum number of points
#' @param rvalues Values where the descriptive functions are evaluated
#' @param file_annotation Gene annotation  
all_analysis = function(namebase,ff=1,min.n=10,rvalues,file_annotation){
    x = do.ppp(namebase=namebase,ff=ff,min.n = min.n)
    parallel::detectCores(logical=FALSE)
    sel = which(!is.na(x))
    pairs1 = t(combn(sel,2))
    x1 = x[sel]
    X = do.call(superimpose, x1)
    pairs11 =  t(combn(length(sel),2))
    kc.l  = lapply(1:nrow(pairs11),function(k){
        Kcross(X,i=levels(marks(X))[pairs11[k,1]],
               j=levels(marks(X))[pairs11[k,2]],r=rvalues,
               correction="border")
    })
    kc = matrix(unlist(lapply(kc.l,function(x) x$border)),
                ncol=length(rvalues),byrow=TRUE)
    sig = oneRow(x=kc,method="all")
    side_out = oneRowSide(x=kc,sig=sig)
    side = side_out$side
    ## do_graph
    load(file_annotation)
    pairs1 = pairs1[sig,]
    sel1 = sort(unique(c(pairs1[,1],pairs1[,2])))
    n = matrix(0,nrow=length(sel1),ncol=length(sel1))
    rownames(n) = sel1
    colnames(n) = sel1
    for(k in 1:length(sig))
        n[rownames(n) == pairs1[k,1],colnames(n) == pairs1[k,2]] = 1
    type = NULL
    for(i in c(-1,1))
        type = cbind(type,apply(side,1,function(x) sum(x == i)))

    out = rep(NA,nrow(type))
    for(k in 1:nrow(type)){
        if(type[k,1] >0 & type[k,2] >0) out[k] = 3 # up and low
        if(type[k,1] >0 & type[k,2] ==0)  out[k] = 1 ## low
        if(type[k,1] == 0 & type[k,2] > 0)  out[k] = 2 ## up
    }
    out_length = 10*apply(type,1,sum)/ncol(side)
     
    g = graph_from_adjacency_matrix(
        adjmatrix = n,
        mode = "max",
        weighted = NULL,
        diag = TRUE,
        )

    pairs1_hgnc_symbol = NULL
    for(k in 1:nrow(pairs1))
        pairs1_hgnc_symbol = rbind(pairs1_hgnc_symbol,
            c(hgnc_symbol[pairs1[k,1]],hgnc_symbol[pairs1[k,2]]))
    
    V(g)$label =  hgnc_symbol[sel1]
    V(g)$label.cex = 1
    E(g)$label1 = pairs1_hgnc_symbol[,1]
    E(g)$label2 = pairs1_hgnc_symbol[,2]
    E(g)$width  =  out_length
    E(g)$out = out
    E(g)$color[E(g)$out == 1] = "red"
    E(g)$color[E(g)$out == 2] = "black"
    E(g)$color[E(g)$out == 3] = "blue"

}
