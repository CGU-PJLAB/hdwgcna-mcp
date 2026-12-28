expected <- jsonlite::fromJSON('/opt/hdwgcna/docker/v1/expected-r-versions.json')
stopifnot(as.character(getRversion()) == '4.5.0')
for (p in names(expected)) stopifnot(packageVersion(p) == package_version(expected[[p]]))

lock <- jsonlite::fromJSON('/opt/hdwgcna/docker/v1/renv.lock', simplifyVector=FALSE)
for (rec in lock$Packages) {
  if (identical(rec$Source, 'GitHub')) {
    actual <- packageDescription(rec$Package)$RemoteSha
    if (!identical(actual, rec$RemoteSha)) stop(rec$Package, ': GitHub commit mismatch')
  }
}
