suppressPackageStartupMessages({library(AnnotationDbi); library(org.Hs.eg.db)})
args <- commandArgs(TRUE)
features <- read.delim(gzfile(args[1]), colClasses = "character")
keys <- sub("\\.[0-9]+$", "", features$feature_id)
mapping <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(keys), keytype = "ENSEMBL", columns = "SYMBOL")
present <- !is.na(mapping$SYMBOL)
numbers <- table(mapping$ENSEMBL[present])
one <- mapping[present & mapping$ENSEMBL %in% names(numbers)[numbers == 1L], ]
symbol <- one$SYMBOL[match(keys, one$ENSEMBL)]
expected <- features$symbol
stopifnot(identical(is.na(symbol), is.na(expected)), all(symbol[!is.na(symbol)] == expected[!is.na(expected)]))
writeLines(c(paste("feature_count",length(keys)), paste("unique_mappings",sum(!is.na(symbol))),
            paste("org.Hs.eg.db",packageVersion("org.Hs.eg.db"))), con = args[2])

