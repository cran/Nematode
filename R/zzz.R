#' @importFrom utils packageVersion
NULL
.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    paste0(
      "Welcome to ", pkgname, " version ", packageVersion(pkgname), "\n",
      "This package is licensed under the GPL (>= 3.0) license.\n",
      "Copyright (C) 2025 Yuxuan He and Dong Wang. All rights reserved."
    )
  )
}
