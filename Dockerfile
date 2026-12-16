FROM rocker/r-ver:4.5.2

# libuv1-dev and zlib1g-dev are for the GUI packages: fs >= 2.0 links the
# system libuv, and httpuv needs zlib. libglpk-dev and libgmp3-dev are for
# igraph (notame's feature clustering).
RUN apt-get update && apt-get install -y \
    git \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    poppler-utils \
    libuv1-dev \
    zlib1g-dev \
    libglpk-dev \
    libgmp3-dev \
    && rm -rf /var/lib/apt/lists/*

ENV RENV_PATHS_LIBRARY=/renv/library
ENV RENV_CONFIG_AUTOLOADER_ENABLED=FALSE
ENV R_LIBS_SITE=/renv/library

WORKDIR /workflow
COPY renv.lock renv.lock
# renv itself is installed at the version renv.lock records (not whatever is
# newest on CRAN), so restore() behaves the same on every build.
RUN RENV_VERSION=$(grep -A1 '"Package": "renv"' renv.lock | sed -n 's/.*"Version": "\(.*\)".*/\1/p') \
 && echo "Installing renv ${RENV_VERSION}" \
 && Rscript -e "v <- '${RENV_VERSION}'; for (u in sprintf(c('https://cran.r-project.org/src/contrib/Archive/renv/renv_%s.tar.gz', 'https://cran.r-project.org/src/contrib/renv_%s.tar.gz'), v)) { ok <- tryCatch({ install.packages(u, repos = NULL, type = 'source'); TRUE }, error = function(e) FALSE, warning = function(w) FALSE); if (ok && packageVersion('renv') == v) break }; stopifnot(packageVersion('renv') == v)"
# renv::restore() resolves a GitHub-sourced package's install-order dependencies by
# fetching its DESCRIPTION live from GitHub, ignoring whatever this lockfile records
# for it -- so WaveICA's own (upstream, not ours) DESCRIPTION under-declaring
# pROC/plsdepot/etc. as Imports (its NAMESPACE imports them regardless) means restore()
# can schedule WaveICA's install before theirs are present. Installing them explicitly
# first guarantees they're already on the library path by the time WaveICA builds,
# regardless of restore()'s internal ordering for that one broken graph edge.
RUN Rscript -e "options(BiocManager.version = '3.22'); renv::install(c('pROC','plsdepot','fdrtool','scatterplot3d','ggfortify','RColorBrewer','ggplot2','gridExtra'), prompt = FALSE); renv::restore(prompt = FALSE)"

COPY . .
# A Windows checkout can give the shell scripts CRLF line endings, which sh
# can't run; strip them.
RUN sed -i 's/\r$//' docker-entrypoint.sh tests/*.sh
# .git is excluded from the build context, so the commit is passed in at
# build time and recorded in each run's Settings sheet / run_parameters.txt:
#   docker build --build-arg GIT_COMMIT=$(git rev-parse --short HEAD) -t notame-workflow .
ARG GIT_COMMIT=unknown
ENV GIT_COMMIT=${GIT_COMMIT}
# The pipeline by default; "gui" as the command starts the setup app instead.
ENTRYPOINT ["sh", "docker-entrypoint.sh"]