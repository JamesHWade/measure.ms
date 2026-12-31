# Copy a netCDF run and correct its `point_count`.
#
#     Rscript tools/qualification/repair_counts.R RUN.CDF COPY.cdf
#
# The runs in the Bioconductor package faahKO were cut down to part of their m/z
# and time range. Their `scan_index` fits the shorter arrays, but `point_count`
# still has the numbers of the full runs. measure_ms_open() refuses such files.
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 2L, !file.exists(arguments[[2]]))
stopifnot(file.copy(arguments[[1]], arguments[[2]]))
Sys.chmod(arguments[[2]], "644")

file <- ncdf4::nc_open(arguments[[2]], write = TRUE)
start <- ncdf4::ncvar_get(file, "scan_index")
count <- diff(c(start, file$var$mass_values$varsize))
stopifnot(count >= 0)
ncdf4::ncvar_put(file, "point_count", as.integer(count))
ncdf4::nc_close(file)
