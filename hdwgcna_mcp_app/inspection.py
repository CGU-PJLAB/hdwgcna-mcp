"""Bounded, read-only readiness checks. Never invokes an analysis runner or reads RDS."""
from __future__ import annotations

import asyncio
import json
import shutil
import subprocess

# These libraries are loaded unconditionally by generated hdWGCNA scripts.
COMMON = ('hdWGCNA', 'WGCNA', 'Seurat', 'tidyverse', 'cowplot', 'patchwork', 'igraph', 'jsonlite')
STEP_TOOLS = {
    'setup_environment': 'initialize_hdwgcna_environment',
    'prepare_data': 'prepare_hdwgcna_data',
    'setup_metacells': 'create_hdwgcna_metacells',
    'test_soft_powers': 'test_hdwgcna_soft_powers',
    'select_soft_power': 'select_hdwgcna_soft_power',
    'construct_network': 'construct_hdwgcna_network',
    'module_connectivity': 'calculate_hdwgcna_module_connectivity',
    'export_modules': 'export_hdwgcna_modules',
    'export_hub_genes': 'export_hdwgcna_hub_genes',
    'plot_kmes': 'plot_hdwgcna_kmes',
    'plot_module_activity_umap': 'plot_hdwgcna_module_activity_umap',
    'plot_module_correlogram': 'plot_hdwgcna_module_correlogram',
    'compute_module_scores': 'compute_hdwgcna_module_scores',
    'enrichment_analysis': 'run_hdwgcna_enrichment_analysis',
    'plot_hub_gene_network': 'plot_hdwgcna_hub_gene_network',
    'plot_gene_network_umap': 'plot_hdwgcna_gene_network_umap',
    'save_results': 'save_hdwgcna_results',
}
EXTRAS = {'module_connectivity': ('harmony',), 'compute_module_scores': ('UCell',),
          'plot_gene_network_umap': ('uwot',), 'enrichment_analysis': ('enrichR',)}
REPORT = ('rmarkdown', 'knitr', 'data.table', 'DT', 'htmltools')
PACKAGES = tuple(dict.fromkeys(COMMON + sum(EXTRAS.values(), ()) + REPORT))
# Support entry points are included in the inventory with registration-only checks.
SUPPORT_TOOLS = {
    'start_hdwgcna_app_step': 'Dispatches workflow stages in a background worker',
    'get_hdwgcna_app_step_status': 'Reads background job status; does not perform analysis',
    'open_hdwgcna_app': 'Opens the App and invokes this inspection',
    'inspect_hdwgcna_tool': 'Performs this readiness inspection',
    'load_hdwgcna_app_saved_run': 'Restores saved progress; does not perform analysis',
    'read_hdwgcna_app_plot': 'Reads an existing plot; does not perform analysis',
    'list_hdwgcna_enrichr_databases': 'Lists remote database names; does not perform analysis',
    'list_hdwgcna_app_enrichment_plots': 'Lists existing enrichment plots; does not perform analysis',
    'read_hdwgcna_app_enrichment_plot': 'Renders an existing PDF preview; does not perform analysis',
    'save_hdwgcna_module_selection': 'Persists validated module selection only; does not run analysis',
    'read_hdwgcna_module': 'Reads validated module CSVs and existing cached static network plots',
}
HOST_LIMITATION = ('Server includes this summary in the open_hdwgcna_app response; '
                    'the host controls whether it displays it in the same message. '
                    'Report readiness only, never claim unexecuted tools passed analysis tests.')


def probe_r() -> dict:
    """Load namespaces only, under the same inherited R environment as analysis."""
    executable = shutil.which('Rscript')
    if not executable:
        return {'error': 'Rscript executable unavailable', 'packages': {}}
    # Base R line protocol avoids depending on jsonlite to report missing jsonlite.
    script = '''cat("HDW_R\\t", R.version.string, "\\n", sep="")
for (p in PACKAGES) {
  msg <- ""
  ok <- tryCatch(suppressWarnings(requireNamespace(p, quietly=TRUE)),
                 error=function(e) {msg <<- conditionMessage(e); FALSE})
  if (!ok && msg == "") msg <- "missing or namespace could not load"
  value <- if (ok) as.character(utils::packageVersion(p)) else gsub("[\\t\\r\\n]", " ", msg)
  cat("HDW_P\\t", p, "\\t", if(ok) "available" else "blocked", "\\t", value, "\\n", sep="")
}
if (requireNamespace("rmarkdown", quietly=TRUE)) {
  cat("HDW_PANDOC\\t", rmarkdown::pandoc_available("1.12.3"), "\\n", sep="")
}
'''.replace('PACKAGES', 'c(' + ','.join(json.dumps(p) for p in PACKAGES) + ')')
    try:
        result = subprocess.run([executable, '--vanilla', '-e', script], capture_output=True,
                                text=True, timeout=20, check=False)
    except (OSError, subprocess.TimeoutExpired) as exc:
        return {'executable': executable, 'error': f'R probe failed: {exc.__class__.__name__}', 'packages': {}}
    packages = {}
    probe = {'executable': executable, 'packages': packages, 'pandoc_available': False, 'pdftoppm_available': bool(shutil.which('pdftoppm'))}
    for line in result.stdout.splitlines():
        fields = line.split('\t')
        if fields[0] == 'HDW_R' and len(fields) == 2:
            probe['version'] = fields[1]
        elif fields[0] == 'HDW_P' and len(fields) == 4:
            packages[fields[1]] = {'available': fields[2] == 'available',
                                    'version' if fields[2] == 'available' else 'reason': fields[3]}
        elif fields[0] == 'HDW_PANDOC' and len(fields) == 2:
            probe['pandoc_available'] = fields[1] == 'TRUE'
    if result.returncode or 'version' not in probe or set(packages) != set(PACKAGES):
        probe['error'] = 'R dependency probe failed or returned incomplete results'
    return probe


def inspect_readiness(registered: set[str], input_rds_path: str | None, probe: dict) -> dict:
    # Retained for caller compatibility; input files do not affect availability.
    tools = []

    def add(name, dependencies, pandoc=False, converter=False, registration_only=False):
        reasons = []
        if name not in registered:
            reasons.append('MCP tool is not registered')
        if registration_only:
            pass
        elif probe.get('error'):
            reasons.append(probe['error'])
        else:
            for package in dependencies:
                item = probe.get('packages', {}).get(package, {})
                if not item.get('available'):
                    reasons.append(f'R package {package}: {item.get("reason", "not verified")}')
            if pandoc and not probe.get('pandoc_available'):
                reasons.append('Pandoc >= 1.12.3 unavailable for HTML report rendering')
        if converter and not probe.get('pdftoppm_available', False):
            reasons.append('pdftoppm unavailable for module network PDF previews')
        item = {'name': name, 'status': 'unavailable' if reasons else 'available'}
        item['check_scope'] = 'registration_only' if registration_only else 'registration_and_dependencies'
        if registration_only:
            item['note'] = 'Registered entry point; runtime behavior and external services have not been tested.'
        if reasons:
            item['reasons'] = reasons
        tools.append(item)

    for step, name in STEP_TOOLS.items():
        add(name, COMMON + EXTRAS.get(step, ()))
    add('generate_hdwgcna_module_network', COMMON, converter=True)
    add('inspect_seurat_metadata', ('Seurat', 'jsonlite'))
    add('generate_hdwgcna_report', REPORT, pandoc=True)
    dependency_checked = {t['name'] for t in tools}
    unclassified = sorted(registered - dependency_checked - SUPPORT_TOOLS.keys())
    for name in sorted(registered - dependency_checked):
        add(name, (), registration_only=True)
    available = [t['name'] for t in tools if t['status'] == 'available']
    unavailable = [{'name': t['name'], 'reasons': t['reasons']}
                   for t in tools if t['status'] == 'unavailable']
    environment_reasons = []
    if probe.get('error'):
        environment_reasons.append(probe['error'])
    else:
        for package in PACKAGES:
            item = probe.get('packages', {}).get(package, {})
            if not item.get('available'):
                environment_reasons.append(f'R package {package}: {item.get("reason", "not verified")}')
        if not probe.get('pdftoppm_available', False):
            environment_reasons.append('pdftoppm unavailable for module network PDF previews')
        if not probe.get('pandoc_available'):
            environment_reasons.append('Pandoc >= 1.12.3 unavailable for HTML report rendering')
    environment_ready = not environment_reasons
    summary = (f"Analysis environment: {'Ready' if environment_ready else 'Not ready'}. "
               f"Registered MCP tools: {len(registered)}. "
               f"Available tools: {len(available)}. Unavailable tools: {len(unavailable)}.")
    registration_only = [t['name'] for t in tools if t['check_scope'] == 'registration_only']
    if registration_only:
        summary += (f' Registration-only checks: {len(registration_only)}; '
                    'runtime behavior and external services have not been tested.')
    return {
        'summary': summary,
        'environment': {'ready': environment_ready, 'reasons': environment_reasons},
        'available_tools': available,
        'unavailable_tools': unavailable,
        'tool_checks': tools,
        'coverage': {
            'scope': 'All registered MCP tools, plus expected analysis entry points',
            'registered_total': len(registered),
            'dependency_checked_tools': sorted(dependency_checked),
            'registration_only_tools': registration_only,
            'unclassified_tools': unclassified,
            'excluded_tools': [],
        },
        'analysis_executed': False,
        'host_display_limitation': HOST_LIMITATION,
    }


async def inspect_hdwgcna(mcp, input_rds_path=None):
    registered = {tool.name for tool in await mcp.list_tools()}
    # Offload the bounded dependency probe; do not block the server event loop.
    probe = await asyncio.to_thread(probe_r)
    return inspect_readiness(registered, input_rds_path, probe)
