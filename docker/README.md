# Docker build files

| Path | Content |
| --- | --- |
| `amd64/` | Build files for the linux/amd64 image |
| `arm64/` | Build file for the linux/arm64 image |
| `r-packages/` | Locked R package versions |
| `vendor/` | corrplot 0.95 source package |
| `verify.py` | Check run during each image build |
| `baseline/` | R environment without hdWGCNA-MCP, used in the benchmark |

The benchmark environment reads `singlecell-test/data` and writes `outputs` in the folder
set by `HDWGCNA_WORKSPACE`, or in the folder that contains this repository.

Build the linux/amd64 image from the repository root:

```sh
docker build --platform linux/amd64 -f docker/amd64/Dockerfile -t hdwgcna-mcp-app:1.0.0-amd64 .
```

Build the linux/arm64 image from the repository root:

```sh
docker build --platform linux/arm64 -f docker/arm64/Dockerfile -t hdwgcna-mcp-app:1.0.0-arm64 .
```

The linux/arm64 image uses the same package versions. Its R environment comes from
`sinnn90/hdwgcna-mcp-app:0.1.2`, an earlier image on Docker Hub. Use 1.0.0 for analysis.
