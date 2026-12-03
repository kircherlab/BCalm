\name{bcalmnews}
\title{BCalm News}
\encoding{UTF-8}

\section{Version 0.100.2 (2026-12-XX)}{
  \itemize{
    \item Corrected the package version in \code{DESCRIPTION}, which still
    reported 0.99.0 for the 0.100.x releases. No code changes.
  }
}

\section{Version 0.100.1 (2026-11-04)}{
  \itemize{
    \item \code{mpra_treat()}: fixed the test statistics for asymmetrical
    (skewed) negative-control distributions. Negative coefficients were
    previously tested against the wrong thresholds; results for symmetric
    controls are unchanged.
    \item Fixed sorting for non-character element IDs (#16): \code{MPRASet()}
    now checks that the DNA/RNA row order matches the locale-aware
    \code{sort()} order used by \pkg{mpra} for the precision weights, and
    \code{create_var_df()} uses base-R ordering instead of
    \code{dplyr::arrange()}.
    \item \code{plot_groups()}: removed ggplot2 deprecation warnings
    (\code{linewidth} vs \code{size}) and requires ggplot2 >= 3.3.0.
  }
}

\section{Version 0.100.0 (2026-03-02)}{
  \itemize{
    \item \code{fit_elements()}: fixed the normalization and now fits the
    \code{"corr_groups"} model by default; gained the \code{normalizeSize}
    and \code{plot} arguments.
    \item Backwards compatibility with older \pkg{mpra} versions: warns and
    falls back to \code{endomorphic = FALSE} when the installed \pkg{mpra}
    does not support the argument.
    \item Added citation information for the BCalm paper
    (BMC Bioinformatics 26:52, 2025).
    \item Updated vignette (removed \pkg{kableExtra} dependency),
    documentation overhaul, and tests moved to \pkg{testthat}.
    \item \code{dplyr} added to Imports; continuous integration and linting
    infrastructure added.
  }
}

\section{Version 0.99}{
  \itemize{
    \item Initial release.
  }
}
