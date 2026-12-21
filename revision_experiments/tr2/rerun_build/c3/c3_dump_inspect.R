x <- readRDS("G:/Submissions/TR2/Pattern Recognition (Elsevier) - Resubmit/rerun_plan/work/c3/logs/dump_MST_Thomas_5d_K5.rds")
cat("dims:", sapply(x$data.list, function(m) paste(dim(m), collapse="x")), "\n")
cat("num:", sapply(x$data.num, paste, collapse="/"), "\n")
l <- x$labels_list[[2]]
cat("rep2 labels table:", names(table(l)), table(l), "\n")
cat("rep2 labels of last", x$data.num[[2]][2], "(outliers):", tail(l, x$data.num[[2]][2]), "\n")
