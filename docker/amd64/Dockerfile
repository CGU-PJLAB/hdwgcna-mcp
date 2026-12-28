# linux/amd64 image of 1.0.0, built from public base images with locked package versions.
# Build from the repository root (see docker/README.md).
FROM python:3.12.15-slim-bookworm@sha256:6a0e06f5ba0b373d051aabd3fffb9b873f27f9a2a3a14bcbe37dee6f0e3bbc70 AS python
FROM rocker/r-ver:4.5.0@sha256:f97b4944221bdc309583dfbc37dc0bf2654cfbd1f330cded047aeec4ae5df7e3 AS runtime
ENV DEBIAN_FRONTEND=noninteractive PATH=/opt/python/bin:$PATH LD_LIBRARY_PATH=/opt/python/lib \
    R_LIBS_USER=/usr/local/lib/R/site-library PYTHONUNBUFFERED=1 \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    RENV_CONFIG_CACHE_ENABLED=FALSE RENV_CONFIG_PAK_ENABLED=FALSE
RUN test "$(uname -m)" = x86_64
COPY --from=python /usr/local /opt/python
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential gfortran cmake pkg-config git curl ca-certificates xz-utils \
    libcurl4-openssl-dev libssl-dev libxml2-dev libgit2-dev libicu-dev \
    libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
    libpng-dev libtiff-dev libjpeg-dev libcairo2-dev libglpk-dev \
    libhdf5-dev libudunits2-dev libgsl-dev libxt-dev libbz2-dev liblzma-dev \
    libreadline-dev libsqlite3-dev libffi-dev libnss3-dev libopenjp2-7-dev \
    liblcms2-dev pandoc && rm -rf /var/lib/apt/lists/*
RUN curl -fL --retry 3 https://poppler.freedesktop.org/poppler-26.06.0.tar.xz -o /tmp/poppler.tar.xz \
    && tar -xf /tmp/poppler.tar.xz -C /tmp \
    && cmake -S /tmp/poppler-26.06.0 -B /tmp/poppler-build \
       -DCMAKE_BUILD_TYPE=Release -DENABLE_UNSTABLE_API_ABI_HEADERS=OFF \
       -DENABLE_QT5=OFF -DENABLE_QT6=OFF -DENABLE_GLIB=OFF \
       -DENABLE_CPP=OFF -DBUILD_GTK_TESTS=OFF -DBUILD_QT5_TESTS=OFF \
       -DBUILD_QT6_TESTS=OFF -DBUILD_CPP_TESTS=OFF -DBUILD_MANUAL_TESTS=OFF \
       -DENABLE_BOOST=OFF -DENABLE_LIBCURL=OFF -DENABLE_GPGME=OFF -DENABLE_NSS3=OFF \
    && cmake --build /tmp/poppler-build -j6 && cmake --install /tmp/poppler-build \
    && ldconfig && rm -rf /tmp/poppler*
WORKDIR /opt/hdwgcna
COPY docker/amd64/requirements.txt /tmp/requirements.txt
RUN python3 -m pip install --no-cache-dir -r /tmp/requirements.txt && rm /tmp/requirements.txt
RUN curl -fL --retry 3 https://cran.r-project.org/src/contrib/Archive/renv/renv_1.1.5.tar.gz -o /tmp/renv.tar.gz \
    && R CMD INSTALL /tmp/renv.tar.gz && rm /tmp/renv.tar.gz
COPY docker/r-packages/ docker/v1/
COPY docker/amd64/restore.R /tmp/restore.R
RUN --mount=type=cache,id=hdwgcna-renv-amd64,target=/root/.cache/R/renv \
    Rscript --vanilla /tmp/restore.R && Rscript --vanilla docker/v1/restore-check.R && rm /tmp/restore.R
COPY docker/vendor/corrplot_0.95.tar.gz /tmp/corrplot_0.95.tar.gz
RUN echo '84a31f675041e589201b4d640753302abc10ccc2c0ca0a409b5153861989d776  /tmp/corrplot_0.95.tar.gz' | sha256sum -c - \
    && R CMD INSTALL -l /usr/local/lib/R/site-library /tmp/corrplot_0.95.tar.gz && rm /tmp/corrplot_0.95.tar.gz \
    && rm -rf /opt/hdwgcna
COPY pyproject.toml README.md /tmp/release/
COPY hdwgcna_mcp_app /tmp/release/hdwgcna_mcp_app
COPY docker/verify.py /tmp/verify.py
WORKDIR /work
RUN python3 -m pip install --no-cache-dir --no-deps --no-build-isolation /tmp/release \
    && python3 /tmp/verify.py && rm -rf /tmp/release /tmp/verify.py

FROM scratch
COPY --from=runtime / /
ENV PATH=/opt/python/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    R_VERSION=4.5.0 R_HOME=/usr/local/lib/R \
    TZ=Etc/UTC CRAN=https://p3m.dev/cran/__linux__/noble/2025-06-12 LANG=en_US.UTF-8 \
    DEBIAN_FRONTEND=noninteractive LD_LIBRARY_PATH=/opt/python/lib \
    R_LIBS_USER=/usr/local/lib/R/site-library PYTHONUNBUFFERED=1 \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    RENV_CONFIG_CACHE_ENABLED=FALSE RENV_CONFIG_PAK_ENABLED=FALSE
LABEL org.opencontainers.image.title="hdWGCNA MCP App" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.source="https://github.com/CGU-PJLAB/hdwgcna-mcp" \
      org.opencontainers.image.description="hdWGCNA MCP server and App with a fixed R 4.5.0 environment"
WORKDIR /work
ENTRYPOINT ["python3", "-m", "hdwgcna_mcp_app.server"]
