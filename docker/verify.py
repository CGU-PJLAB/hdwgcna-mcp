"""Verify the installed MCP tools and bundled App without running an analysis."""

import asyncio
from pathlib import Path

from fastmcp import Client

from hdwgcna_mcp_app.app import APP_RESOURCE_URI
from hdwgcna_mcp_app.inspection import inspect_hdwgcna
from hdwgcna_mcp_app.server import mcp


async def verify() -> None:
    expected_html = Path('/tmp/release/hdwgcna_mcp_app/view/dist/index.html').read_text(encoding='utf-8')
    async with Client(mcp) as client:
        names = {tool.name for tool in await client.list_tools()}
        assert {'generate_hdwgcna_report', 'plot_hdwgcna_module_correlogram', 'open_hdwgcna_app'} <= names, names
        resource = await client.read_resource(APP_RESOURCE_URI)
        assert any(getattr(item, 'text', None) == expected_html for item in resource)

    readiness = await inspect_hdwgcna(mcp)
    assert readiness['environment']['ready'], readiness['environment']
    assert not readiness['unavailable_tools'], readiness['unavailable_tools']
    print(f'Verified {len(names)} MCP tools, runtime readiness and bundled App HTML.')


if __name__ == '__main__':
    asyncio.run(verify())
