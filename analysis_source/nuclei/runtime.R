#!/usr/bin/env Rscript
# Install the four R package overlays in an explicitly supplied Linux library.
# The check mode reads package versions without changing the environment.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, args[1] %in% c("install","check"))
lib <- normalizePath(args[2],mustWork=FALSE)
if(args[1]=="install") dir.create(lib,recursive=TRUE,showWarnings=FALSE)
.libPaths(c(lib,.libPaths()))
required <- c(DelayedMatrixStats="1.28.1",DropletUtils="1.26.0",SoupX="1.6.2",Seurat="5.5.0",
              scDblFinder="1.23.4",SingleCellExperiment="1.28.0",rhdf5="2.50.2",Matrix="1.7.5")
matches <- function(pkg) {
  path <- find.package(pkg,quiet=TRUE)
  length(path)>0L && package_version(packageDescription(pkg,fields="Version"))==package_version(required[[pkg]])
}
if(args[1]=="install") {
  for(pkg in names(required)[1:4]) {
    if(matches(pkg)) next
    archive <- paste0(pkg,"_",required[[pkg]],".tar.gz")
    urls <- if(pkg %in% c("DelayedMatrixStats","DropletUtils")) {
      c(paste0("https://bioconductor.org/packages/3.20/bioc/src/contrib/",archive),
        paste0("https://bioconductor.org/packages/3.20/bioc/src/contrib/Archive/",pkg,"/",archive))
    } else {
      c(paste0("https://cran.r-project.org/src/contrib/",archive),
        paste0("https://cran.r-project.org/src/contrib/Archive/",pkg,"/",archive))
    }
    dest <- tempfile(fileext=".tar.gz")
    success <- FALSE
    for(url in urls) {
      success <- tryCatch(utils::download.file(url,dest,mode="wb",quiet=TRUE)==0L,error=function(e) FALSE)
      if(success) break
    }
    if(!success) stop("Could not download pinned source ",archive)
    extract <- tempfile()
    dir.create(extract)
    utils::untar(dest,files=paste0(pkg,"/DESCRIPTION"),exdir=extract)
    description <- read.dcf(file.path(extract,pkg,"DESCRIPTION"))
    stopifnot(description[1,"Package"]==pkg,package_version(description[1,"Version"])==package_version(required[[pkg]]))
    utils::install.packages(dest,repos=NULL,type="source",lib=lib)
    if(!matches(pkg)) stop("The pinned overlay failed to install: ",pkg)
  }
}
ok <- vapply(names(required),matches,logical(1))
print(data.frame(package=names(required),required=unname(required),matches=unname(ok)),row.names=FALSE)
if(!all(ok)) stop("The installed R packages differ from the replay environment")
