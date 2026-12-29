# hdWGCNA-MCP benchmark

Results, code and conversation logs of the 75 benchmark runs in the manuscript, plus the client tests and the re-execution of saved scripts.

## Contents

| Path | Content |
|---|---|
| `runs.csv` | One row per run: model, mode, agreement with the R reference, time, tokens, cost |
| `stages.csv` | One row per stage of each run |
| `runs/` | One folder per run |
| `evaluation_code/` | Prompts, scripts that drove Goose, and scripts that compared each run with the reference |
| `client_tests/` | One app run each in VS Code, ChatGPT, Claude Desktop and Google Antigravity |
| `reexecution/` | The 26 R scripts saved by `Qwen3.8-27B_App_run1`, run again in a new container |
| `example_run/` | Output folder of `Qwen3.8-27B_App_run1`, with all plots and app job files. Its Seurat objects and TOM file are in the [benchmark-example-run](https://github.com/CGU-PJLAB/hdwgcna-mcp/releases/tag/benchmark-example-run) release |

Run folders are named `<model>_<mode>_run<N>[_P<N>]`. `P1` to `P5` are the prompt variants; app runs have none.

| Mode | Runs | Agreed with the reference |
|---|---|---|
| App | 30 | 30 |
| natural-language | 30 | 27 |
| no-MCP | 15 | 11 |

Runs that did not agree with the reference are included.

## Files in a run folder

- App and natural-language runs: `tables/` (five result tables), `scripts/` (R scripts), `results/` (step logs and results), `dataset_inspection/`, and `history/` when a step was run more than once.
- no-MCP runs: code, tables, logs and reports in the folders the model chose. `_other_output_folders/` holds files it saved outside its named folder.
- `run_record/`: `conversation.json` (Goose session with token use), `run_manifest.json` (model, settings, tool calls, versions), `events.jsonl` (prompts sent and actions in the app), `comparison_with_reference.json`, and `original_output_sha256.txt` (checksums of the original output files, including those left out here).

Text files over 1 MB are compressed as `.gz`. R can read a compressed CSV directly with `read.csv()`.

## Not included

- Seurat objects (`.rds`) and TOM files (`.rda`), which the saved scripts recreate. Those of the example run are in the release linked above.
- Plots and app job files, except in `example_run/`, and Enrichr library files downloaded by the models.
- Chat logs of the client tests.

## R reference analysis

- `hdwgcna_R_reference.zip` in the [1.0.0](https://github.com/CGU-PJLAB/hdwgcna-mcp/releases/tag/1.0.0) release: R script and result tables of the reference analysis.
- `evaluation_code/check.py`: compares app and natural-language runs with the R reference.
- `evaluation_code/check_nomcp.py`: compares no-MCP runs with the R reference.

## Changes to the files

The user name in file paths was replaced with `USER`, the storage location with `/Volumes/ARCHIVE`, and the address of the local model server with `LOCAL_SERVER`. In the release files, the user name was replaced with `USER___`. Changed files therefore no longer match `original_output_sha256.txt`. No results were changed.

To rerun a script, replace the paths in it with your own.

## Data

The input dataset is GSE208081 in the Gene Expression Omnibus. The Seurat object used in all runs, `GSE208081_MHb_neuronmap.rds`, is in the [1.0.0](https://github.com/CGU-PJLAB/hdwgcna-mcp/releases/tag/1.0.0) release. Image: `sinnn90/hdwgcna-mcp-app:1.0.0`.
