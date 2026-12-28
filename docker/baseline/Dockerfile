ARG SOURCE_IMAGE=sinnn90/hdwgcna-mcp-app:0.1.2
FROM ${SOURCE_IMAGE} AS analysis-runtime

# Strip the server, its bundled UI and the MCP SDKs before copying the runtime.
WORKDIR /work
RUN python3 -m pip uninstall -y hdwgcna-mcp-app fastmcp fastmcp-slim mcp \
    && rm -rf /opt/hdwgcna /opt/hdwgcna-release \
    && python3 -c 'from importlib.util import find_spec; assert all(find_spec(name) is None for name in ("hdwgcna_mcp_app", "fastmcp", "mcp"))' \
    && test ! -e /opt/python/bin/hdwgcna-mcp-app

# Start fresh so the discarded files and the server entrypoint are absent from
# the distributed image, including its underlying layers.
FROM scratch
COPY --from=analysis-runtime / /

ENV PATH=/opt/python/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
    R_VERSION=4.5.0 R_HOME=/usr/local/lib/R \
    TZ=Etc/UTC CRAN=https://p3m.dev/cran/__linux__/noble/2025-06-12 LANG=en_US.UTF-8 \
    DEBIAN_FRONTEND=noninteractive LD_LIBRARY_PATH=/opt/python/lib \
    R_LIBS_USER=/usr/local/lib/R/site-library PYTHONUNBUFFERED=1 \
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    RENV_CONFIG_CACHE_ENABLED=FALSE RENV_CONFIG_PAK_ENABLED=FALSE

ARG SOURCE_IMAGE
ARG SOURCE_IMAGE_ID
LABEL org.opencontainers.image.title="hdWGCNA Docker-only baseline" \
      org.opencontainers.image.base.name="${SOURCE_IMAGE}" \
      org.hdwgcna.baseline.source-image-id="${SOURCE_IMAGE_ID}"
WORKDIR /work
CMD ["/bin/bash"]
