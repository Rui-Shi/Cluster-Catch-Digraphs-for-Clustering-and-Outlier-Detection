pk <- c("spatstat","hypercube","MASS","igraph","dbscan","FNN","here","cluster","doParallel","foreach","isotree")
for (p in pk) cat(p, requireNamespace(p, quietly=TRUE), "\n")
cat(R.version.string, "\n")
