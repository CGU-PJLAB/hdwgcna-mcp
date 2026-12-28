"""Readiness integration tests, runnable without installing pytest."""
import asyncio
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from fastmcp import Client
from hdwgcna_mcp_app import inspection
from hdwgcna_mcp_app.app import APP_RESOURCE_URI
from hdwgcna_mcp_app.server import mcp
from hdwgcna_mcp_app.runners.hdwgcna import HDWGCNA_STEPS


def healthy():
    return {'version': 'R test', 'pandoc_available': True, 'pdftoppm_available': True,
            'packages': {p: {'available': True, 'version': 'test'} for p in inspection.PACKAGES}}


def payload(result):
    assert not result.is_error
    return json.loads(next(c.text for c in result.content if c.type == 'text'))


class InspectionTests(unittest.TestCase):
    def test_open_input_missing_dependencies_and_readonly(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / 'input.rds'
            # Deliberately invalid RDS: readiness must not deserialize input.
            source.write_bytes(b'not RDS: must never deserialize in readiness check')
            before = hashlib.sha256(source.read_bytes()).hexdigest()
            probe = healthy()
            async def check():
                async with Client(mcp) as client:
                    tools = {t.name for t in await client.list_tools()}
                    self.assertEqual(set(inspection.STEP_TOOLS), set(HDWGCNA_STEPS))
                    self.assertTrue(set(inspection.STEP_TOOLS.values()) <= tools)
                    self.assertIn('inspect_hdwgcna_tool', tools)
                    covered = set(inspection.STEP_TOOLS.values()) | {'inspect_seurat_metadata', 'generate_hdwgcna_report', 'generate_hdwgcna_module_network'}
                    self.assertEqual(tools, covered | set(inspection.SUPPORT_TOOLS))
                    for input_path in (None, str(source)):
                        args = {} if input_path is None else {'input_rds_path': input_path}
                        data = payload(await client.call_tool('open_hdwgcna_app', args))
                        ready = data['readiness']
                        self.assertEqual(len(ready['available_tools']) + len(ready['unavailable_tools']), len(tools))
                        self.assertEqual(ready['coverage']['registered_total'], len(tools))
                        self.assertEqual(ready['coverage']['unclassified_tools'], [])
                        self.assertIn(f'Registered MCP tools: {len(tools)}. Available tools: {len(tools)}. Unavailable tools: 0.', data['status_summary'])
                        self.assertEqual(set(ready['available_tools']), tools)
                        self.assertEqual(ready['coverage']['excluded_tools'], [])
                        self.assertEqual(set(ready['coverage']['registration_only_tools']), set(inspection.SUPPORT_TOOLS))
                        self.assertEqual(data['tool_checks'], ready['tool_checks'])
                        checks = {t['name']: t for t in ready['tool_checks']}
                        self.assertEqual(checks['get_hdwgcna_app_step_status']['check_scope'], 'registration_only')
                        self.assertEqual(checks['construct_hdwgcna_network']['check_scope'], 'registration_and_dependencies')
                        self.assertIn('runtime behavior and external services have not been tested', data['status_summary'])
                        self.assertEqual(ready['unavailable_tools'], [])
                        self.assertTrue(ready['environment']['ready'])
                        self.assertFalse(ready['analysis_executed'])
                        self.assertNotIn('input', ready)
                        self.assertNotIn('RDS', ready['summary'])
                        self.assertEqual(data['status_summary'], ready['summary'])
                        self.assertEqual(data['unavailable_tools'], [])
                        self.assertIn('Check your data before you begin', str(await client.read_resource(APP_RESOURCE_URI)))
                    probe['packages']['enrichR'] = {'available': False, 'reason': 'missing package'}
                    # Only the enrichment tool requires enrichR.
                    for name in ('inspect_hdwgcna_tool', 'open_hdwgcna_app'):
                        data = payload(await client.call_tool(name, {'input_rds_path': str(source)}))
                        ready = data.get('readiness', data)
                        self.assertEqual([t['name'] for t in ready['unavailable_tools']], ['run_hdwgcna_enrichment_analysis'])
                        self.assertIn('calculate_hdwgcna_module_connectivity', ready['available_tools'])
                        self.assertFalse(ready['environment']['ready'])
                        self.assertTrue(any('enrichR' in reason for t in ready['unavailable_tools'] for reason in t['reasons']))
                    probe['error'] = 'Rscript executable unavailable'
                    data = payload(await client.call_tool('open_hdwgcna_app'))
                    self.assertEqual(len(data['readiness']['unavailable_tools']), 20)
                    self.assertEqual(set(data['available_tools']), set(inspection.SUPPORT_TOOLS))
                    self.assertIn('Check your data before you begin', str(await client.read_resource(APP_RESOURCE_URI)))
            with patch.object(inspection, 'probe_r', return_value=probe), \
                 patch('hdwgcna_mcp_app.server.run_hdwgcna_step_impl', side_effect=AssertionError('analysis forbidden')), \
                 patch('hdwgcna_mcp_app.server.explore_dataset_impl', side_effect=AssertionError('RDS reading forbidden')), \
                 patch('hdwgcna_mcp_app.app.load_saved_hdwgcna_progress', side_effect=AssertionError('old results forbidden')):
                asyncio.run(check())
            self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(), before)
            self.assertEqual(list(Path(directory).iterdir()), [source])

    def test_new_tool_cannot_silently_escape_coverage(self):
        result = inspection.inspect_readiness({'new_analysis_tool'}, None, healthy())
        self.assertEqual(result['coverage']['unclassified_tools'], ['new_analysis_tool'])
        self.assertIn('new_analysis_tool', result['available_tools'])
        self.assertIn('new_analysis_tool', result['coverage']['registration_only_tools'])
        self.assertEqual(result['coverage']['excluded_tools'], [])

    def test_unregistered_invalid_input_and_missing_pandoc(self):
        result = inspection.inspect_readiness(set(), '/absent.rds', healthy())
        self.assertEqual(len(result['unavailable_tools']), 20)
        self.assertTrue(all('MCP tool is not registered' in t['reasons'] for t in result['unavailable_tools']))
        registered = set(inspection.STEP_TOOLS.values()) | {'inspect_seurat_metadata', 'generate_hdwgcna_report', 'generate_hdwgcna_module_network'}
        with tempfile.TemporaryDirectory() as directory:
            for path in (directory, directory + '/absent.rds'):
                result = inspection.inspect_readiness(registered, path, healthy())
                self.assertEqual(len(result['available_tools']), 20)
                self.assertNotIn('input', result)
        probe = healthy()
        probe['pandoc_available'] = False
        result = inspection.inspect_readiness(registered, None, probe)
        self.assertEqual(len(result['unavailable_tools']), 1)
        self.assertIn('Pandoc', next(t for t in result['unavailable_tools'] if t['name'] == 'generate_hdwgcna_report')['reasons'][0])

    def test_input_paths_are_ignored_without_filesystem_checks(self):
        registered = set(inspection.STEP_TOOLS.values()) | {'inspect_seurat_metadata', 'generate_hdwgcna_report', 'generate_hdwgcna_module_network'}
        with patch('pathlib.Path.is_file', side_effect=AssertionError('input inspection forbidden')):
            for path in (None, '/absent.rds', '/some/directory', 'invalid\x00path'):
                result = inspection.inspect_readiness(registered, path, healthy())
                self.assertEqual(len(result['available_tools']), 20)
                self.assertEqual(result['unavailable_tools'], [])
                self.assertTrue(result['summary'].isascii())

    def test_missing_registration_does_not_misreport_environment(self):
        result = inspection.inspect_readiness(set(), None, healthy())
        self.assertTrue(result['environment']['ready'])
        self.assertEqual(len(result['unavailable_tools']), 20)

    def test_probe_missing_executable_timeout_and_incomplete(self):
        with patch.object(inspection.shutil, 'which', return_value=None):
            self.assertIn('unavailable', inspection.probe_r()['error'])
        def timeout(command, **kwargs):
            self.assertEqual(kwargs['timeout'], 20)
            self.assertEqual(command[1], '--vanilla')
            self.assertNotIn('readRDS', command[-1])
            self.assertNotIn('RunEnrichr', command[-1])
            raise subprocess.TimeoutExpired(command, kwargs['timeout'])
        with patch.object(inspection.shutil, 'which', return_value='/test/Rscript'):
            with patch.object(inspection.subprocess, 'run', side_effect=timeout):
                self.assertIn('TimeoutExpired', inspection.probe_r()['error'])
            with patch.object(inspection.subprocess, 'run', return_value=subprocess.CompletedProcess([], 0, 'HDW_R\tR test\n', '')):
                self.assertIn('incomplete', inspection.probe_r()['error'])

    def test_parse_unloadable_package(self):
        rows = ['HDW_R\tR test'] + [f'HDW_P\t{p}\tavailable\t1.0' for p in inspection.PACKAGES if p != 'Seurat']
        rows += ['HDW_P\tSeurat\tblocked\tnamespace load failed', 'HDW_PANDOC\tTRUE']
        with patch.object(inspection.shutil, 'which', return_value='/test/Rscript'), patch.object(inspection.subprocess, 'run', return_value=subprocess.CompletedProcess([], 0, '\n'.join(rows), '')):
            probe = inspection.probe_r()
        self.assertNotIn('error', probe)
        self.assertEqual(probe['packages']['Seurat'], {'available': False, 'reason': 'namespace load failed'})
        self.assertTrue(probe['pandoc_available'])


if __name__ == '__main__':
    unittest.main()
