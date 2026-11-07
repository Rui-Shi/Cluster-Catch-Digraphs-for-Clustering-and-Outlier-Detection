#!/usr/bin/env Rscript
tt1 = Sys.time()
source(here::here("R/ccds/UN_CCD.R"))
source(here::here("R/ccds/mKNN_CCD_functions.R"))
source(here::here("R/general_functions/count.R"))
source(here::here("R/general_functions/Uni-Gau_cls.R"))
source(here::here("R/ccds/quantile_table.R")); load_quantile_table(here::here("R/NN-test_quantile/NN-test-simul_100d_999%.RData"))
source(here::here("R/general_functions/ratio2.R"))

library(parallel)
library(doParallel)
library(MASS)
library(igraph)

d = 100
iteN = 1000
method = "descend"
cores = detectCores()
# cores = 24 # 13900K

if(d==2){quant=0.85 # the level of K-test
} else if(d==3) {
  quant=0.90
} else if(d==5) {
  quant=0.95
} else if(d==10) {
  quant=0.99
} else {
  quant=0.999
}

# simulation settings
kappa1 = 0
mu1 = ratio[7]
expand1 = 0
r = 0.1
kappa2 = 6
scale = 0.005
mu2 = ratio[7]
expand2 = 0
slen = 1
kappa_O = 20

# main function for outlier function
# datax: the data set
# simul: the simulated windows or envelope 
NNCCD.outlier = function(datax, simul){
  set.seed(321)
  graph <- nnccd_clustering_quantile(datax, low.num=3, quantile="lower", 
                                     method=method, dom.method="greedy2", 
                                     simul=simul, niter=100)
  NN.result = nnccd.silhouette(graph,datax,cls=NULL,ind=NULL, lenDlimit=Inf)
  NN.result = c(graph,NN.result)
  
  # a list of clusters of the dataset
  nnccd.clusters = lapply(1:NN.result$si.ind, function(x){return(datax[NN.result$label==x,])})
  
  #the cover info of each Dominated graph
  catch.num = NN.result$catch
  ddatax = as.matrix(dist(datax))
  catch.info = lapply(1:NN.result$si.ind, function(x){return(datax[ddatax[NN.result$Int.D[x],]<=NN.result$Int.R[x],])})
  
  #find the max density delta such that the KS-CCD for each Dominated graph is connected
  delta.max = sapply(catch.info, connected.ksccd.m)
  
  # find the connected components for each cluster with the delta obtained above.
  cluster.component = lapply(1:NN.result$si.ind, function(x){
    return(ksccd.connected(nnccd.clusters[[x]],delta.max[x],sequential=FALSE,alpha=0.05)$member)})
  return(c(clusters=list(nnccd.clusters),label=list(cluster.component)))
}


# simulate clusters of random sizes and positions
# simulate clusters of random sizes and positions
set.seed(124) # 124 as the SUN-MCCD Thomas d = 50, 100 drivers (user, 2026-11-07): under 123 and 1234 one data set has more than the 1000 points the d = 100 NN table covers
data.listNum = lapply(1:iteN, function(x){
  data_simu =  Uni.Gau_cls(d, kappa1, r, mu1, expand1, kappa2, scale, mu2, expand2, slen, kappa_O)
  cls1 = data_simu$Matérn_children
  cls2 = data_simu$Thomas_children
  cls3 = data_simu$noise
  outlier = data_simu$Outlier
  return(c(data = list(rbind(cls1, cls2, cls3, outlier)), num = list(data_simu$num)))
})

data.list = lapply(1:iteN, function(x){
  return(data.listNum[[x]]$data)
})

data.num = lapply(1:iteN, function(x){
  return(data.listNum[[x]]$num)
})


t1 = Sys.time()
# cores = detectCores()
cl <- makeCluster(cores)
registerDoParallel(cl)
outlier.result = foreach(x=data.list,.packages = c("MASS","cluster","igraph")) %dopar% NNCCD.outlier(x, simul)
stopCluster(cl)
t2 = Sys.time()
t2-t1

count.result = foreach(x=1:iteN,.combine = rbind) %do% count1(x)
mean = c(mean(count.result[,1]),mean(count.result[,2]), mean(count.result[,3]))
print(paste("The mean success rate is", mean[1],",","the mean true negative rate is", 1-mean[2], ",", "and the mean F2-score is", mean[3]))

# outlier.result[[1]]$clusters
# x = 10
# len = length(outlier.result[[x]]$clusters)
# for(i in 1:len){
#   p = 2*i
#   plot(x=outlier.result[[x]]$cluster[[i]][,1],y=outlier.result[[x]]$cluster[[i]][,2], asp=1,ylim=c(0,1),xlim=c(0,1), pch = p)
# }

save.image(here::here("simulations/outlier_detection/UN-MCCDs/Simulation/Complex_Clusters/Thomas/100d_clx_cls.RData"))
tt2 = Sys.time()
tt2-tt1