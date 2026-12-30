# hdWGCNA-MCP

hdWGCNA-MCP runs [hdWGCNA](https://github.com/smorabit/hdWGCNA) co-expression network
analysis of single-cell RNA-seq data from an AI chat client. It provides an interactive
app with a fixed workflow and 31 [MCP](https://modelcontextprotocol.io) tools. The scripts,
parameters, logs, and results of every step are saved in one output folder.

## Documentation

For installation, parameter settings, and the steps to reproduce the manuscript analysis,
please refer to the [hdWGCNA-MCP User Guide](https://app.notion.com/p/44659a0bfaaf811c96e6c23f369cdbbf).

## Requirements

- Docker
- An MCP client. App mode needs a client that supports MCP Apps, such as Goose.
- A Seurat object saved as an `.rds` file, with normalized expression, a
  dimensionality reduction, and metadata columns for cell type, sample, and condition

The image is available for linux/arm64 and linux/amd64, and Docker selects the matching
version. For an example dataset of 7,498 cells and 32,285 genes, the analysis used up to
8.7 GiB of memory, excluding file cache.

## Installation

```sh
docker pull sinnn90/hdwgcna-mcp-app:1.0.0
```

Add the server to the MCP settings of the client. Replace `/path/to/project` with the
folder that holds the input file and will hold the results. Use the same path in all
three places.

```json
{
  "mcpServers": {
    "hdwgcna": {
      "command": "docker",
      "args": [
        "run", "--rm", "-i", "--init",
        "--mount", "type=bind,src=/path/to/project,dst=/path/to/project",
        "--workdir", "/path/to/project",
        "sinnn90/hdwgcna-mcp-app:1.0.0"
      ]
    }
  }
}
```

From a copy of this repository, `launch-docker.sh` starts the same image. Set
`HDWGCNA_WORKSPACE` to the project folder.

## Usage

**App mode.** Ask the model to `Open hdwgcna APP`, then follow the six pages:

1. Start & inspect data
2. Prepare data
3. Select network
4. Modules overview
5. Explore module
6. Review & finish

An interrupted analysis can be resumed with **Continue saved analysis**.

**Natural-language mode.** Describe the step and its parameters in the chat. The model
calls the same analysis tools. If no soft power is given, the tool returns a suggested
value and asks for confirmation before it builds the network.

Enrichment analysis sends gene symbols to the [Enrichr](https://maayanlab.cloud/Enrichr/)
web service. When a commercial model is used, prompts and result summaries are also sent
to the model provider.

See [Output files](docs/output-files.md) for the content of the output folder.

## Repository contents

| Path | Content |
| --- | --- |
| `hdwgcna_mcp_app/` | MCP server and analysis tools |
| `frontend/`, `src/view/` | App interface source |
| `docker/` | Docker build files |
| `docs/` | Output file guide |
| `tests/` | Automated tests |
| `benchmarking/` | Benchmark runs and evaluation code |

## Version

| Image | Digest |
| --- | --- |
| `sinnn90/hdwgcna-mcp-app:1.0.0` | `sha256:fcd96ea61491d0437abb6a7cc4d39f1185117e702d6661fb4a52be57f0c6de84` |
| linux/arm64 | `sha256:0663158c46a0cfdd226adaa21bf645d5b51d3551c40434baeb5b59a661461124` |
| linux/amd64 | `sha256:d3d6d936e054db09217775e18b34295cdb582577c7e6019fa72840b436b9d830` |

The image contains R 4.5.0, hdWGCNA 0.4.12, WGCNA 1.74, Seurat 5.6.0, and Python 3.12.15.
