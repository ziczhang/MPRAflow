# Legacy standalone entry point. The Nextflow workflow calls fitModelCombined.py directly.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
helper <- file.path(dirname(normalizePath(script)), "fitModelCombined.py")
quit(status=system2("python", shQuote(c(helper, commandArgs(trailingOnly=TRUE)))))
