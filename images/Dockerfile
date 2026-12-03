# R image for steps 06 and 07 (jasongallant/r4guts).
# Pinned to the reference environment the step-07 knits and the Methods use: R 4.4.0, Bioconductor 3.20, and the
# exact package versions in renv.lock, captured from the R library the analyses were run with.
#
# Build and publish (from this directory), then pull on a cluster with Singularity:
#   docker build --platform linux/amd64 -t r4guts:4.4.0 .
#   docker tag r4guts:4.4.0 jasongallant/r4guts:4.4.0
#   docker push jasongallant/r4guts:4.4.0
#   singularity pull ${root}/images/r4guts.sif docker://jasongallant/r4guts:4.4.0
#
# To change a package version: install it locally, regenerate renv.lock, rebuild.
FROM rocker/verse:4.4.0

USER root

# System libraries for adespatial (sf, spdep), igraph, gsl and flextable.
RUN apt-get update && apt-get install -y --no-install-recommends \
        libgdal-dev libgeos-dev libproj-dev libudunits2-dev libglpk-dev libgsl-dev \
        libxt6 imagemagick libmagick++-dev libfftw3-dev libharfbuzz-dev libfribidi-dev \
    && rm -rf /var/lib/apt/lists/*

# Restore the locked package set into the site library. Posit Package Manager serves Ubuntu jammy binaries where
# the locked version is available; other versions are built from source.
COPY renv.lock /opt/r4guts/renv.lock
ENV RENV_PATHS_CACHE=/tmp/renv-cache
RUN R -q -e "install.packages('renv', repos = 'https://packagemanager.posit.co/cran/__linux__/jammy/latest')" \
 && R -q -e "renv::restore(lockfile = '/opt/r4guts/renv.lock', library = .libPaths()[1], \
                           repos = c(CRAN = 'https://packagemanager.posit.co/cran/__linux__/jammy/latest'), \
                           prompt = FALSE)" \
 && R -q -e "stopifnot(as.character(getRversion()) == '4.4.0'); \
             lf <- jsonlite::fromJSON('/opt/r4guts/renv.lock'); \
             want <- vapply(lf\$Packages, function(p) as.character(package_version(p\$Version)), ''); \
             have <- vapply(names(want), function(p) tryCatch(as.character(packageVersion(p)), error = function(e) 'MISSING'), ''); \
             bad <- want[want != have]; \
             if (length(bad)) { print(rbind(want = bad, have = have[names(bad)])); stop('version mismatch') }" \
 && rm -rf /tmp/renv-cache /tmp/downloaded_packages

# LaTeX packages for the six step-07 stages that knit to PDF with xelatex (03, 04, 06, 07, 08, 10). rocker/verse's
# TeX Live lacks fontspec, booktabs, float and kableExtra's table packages, and cannot install them at knit time.
# This is the package set of the TinyTeX installation those PDFs were knit with (tlmgr info --list
# --only-installed, minus tlgpg, scheme-infraonly and extractbb, which TeX Live 2024 ships inside dvipdfmx). tlmgr's
# repository in rocker/verse:4.4.0 is the dated archive texlive.info/tlnet-archive/2024/06/13, so this layer installs
# the same versions on every build. Placed after the R layers so a rebuild reuses them. check_latex.tex fails the
# build if a needed package is missing.
RUN tlmgr install \
        amscls amsfonts amsmath atbegshi atveryend auxhook babel bibtex bigintcalc bitset bookmark booktabs \
        cm colortbl ctablestack dehyph dvipdfmx dvips ec environ epstopdf epstopdf-pkg etex etexcmds \
        etoolbox euenc fancyvrb filehook firstaid float fontspec framed geometry gettitlestring \
        glyphlist graphics graphics-cfg graphics-def helvetic hycolor hyperref hyph-utf8 hyphen-base iftex \
        inconsolata infwarerr intcalc knuth-lib kpathsea kvdefinekeys kvoptions kvsetkeys l3backend \
        l3kernel l3packages latex latex-amsmath-dev latex-bin latex-fonts latex-tools-dev latexconfig \
        latexmk letltxmacro lm lm-math ltxcmds lua-alt-getopt lua-uni-algos luahbtex lualatex-math lualibs \
        luaotfload luatex luatexbase makecell mdwtools metafont mfware modes multirow natbib pdfescape \
        pdflscape pdftex pdftexcmds plain psnfss refcount rerunfilecheck selnolig stringenc symbol tabu tex \
        tex-ini-files texlive-scripts texlive-scripts-extra threeparttable threeparttablex times tipa tools \
        trimspaces ulem unicode-data unicode-math uniquecounter url varwidth wrapfig xcolor xetex \
        xetexconfig xkeyval xunicode zapfding
COPY check_latex.tex /opt/r4guts/check_latex.tex
RUN cd "$(mktemp -d)" && xelatex -interaction=nonstopmode -halt-on-error /opt/r4guts/check_latex.tex \
 && cd / && rm -rf /tmp/tmp.*
