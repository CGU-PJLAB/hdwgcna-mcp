# Same lock file as 1.0.0; only the binary source is x86_64 and dated to the day of the lock file.
# renv rewrites Posit URLs on x86_64 and breaks this one, which is already complete.
options(renv.config.ppm.enabled=FALSE, repos=c(CRAN="https://cloud.r-project.org"), Ncpus=6, timeout=1800)
renv::restore(lockfile="/opt/hdwgcna/docker/v1/renv.lock", library="/usr/local/lib/R/site-library",
  repos=c(CRAN="https://packagemanager.posit.co/cran/2026-11-19/bin/linux/noble-x86_64/4.5"), prompt=FALSE)
