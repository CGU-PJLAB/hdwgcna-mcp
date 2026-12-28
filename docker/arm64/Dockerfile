# linux/arm64 image of 1.0.0, used for the benchmark.
# The base image holds the R environment and is not published (see docker/README.md).
FROM sinnn90/hdwgcna-mcp-app:0.1.2 AS runtime
RUN python3 -m pip uninstall -y hdwgcna-mcp-app \
    && rm -rf /opt/hdwgcna /opt/hdwgcna-release
COPY pyproject.toml README.md /tmp/release/
COPY hdwgcna_mcp_app /tmp/release/hdwgcna_mcp_app
COPY docker/verify.py /tmp/verify.py
WORKDIR /work
RUN python3 -m pip install --no-cache-dir --no-deps --no-build-isolation /tmp/release \
    && python3 /tmp/verify.py \
    && rm -rf /tmp/release /tmp/verify.py

# Start from an empty image so that earlier releases are absent from every layer.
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
