"""Read-only MCP tools that expose bounded workbench evidence over stdio."""

import json
import os
import re
from urllib.error import URLError
from urllib.request import urlopen

from mcp.server.fastmcp import FastMCP

from .review_assistant import evidence
from .skills import evidence_catalog


mcp = FastMCP('BioHarness Evidence')


def _run(run_id):
    if not re.fullmatch(r'[A-Za-z0-9_-]{1,72}', run_id):
        raise ValueError('Enter a valid workbench run ID.')
    port = int(os.environ.get('BIOHARNESS_PORT', '8766'))
    if not 1 <= port <= 65535:
        raise ValueError('Invalid localhost port.')
    try:
        with urlopen(f'http://127.0.0.1:{port}/api/runs/{run_id}', timeout=5) as reply:
            raw = reply.read(2_000_001)
    except URLError:
        raise ValueError('Start the local BioHarness workbench and verify the run ID.') from None
    if len(raw) > 2_000_000:
        raise ValueError('Run document exceeds the evidence tool limit.')
    return json.loads(raw)


@mcp.tool()
def public_references() -> dict:
    """List curated public sources, method scope, and parameter provenance guidance."""
    return evidence_catalog()


@mcp.tool()
def run_evidence(run_id: str) -> dict:
    """Read code-gate statuses, aggregate metrics, and public references for a local run."""
    run = _run(run_id)
    return {'run_id': run_id, 'status': run['status'], 'cards': evidence(run, evidence_catalog())}


@mcp.tool()
def run_progress(run_id: str) -> dict:
    """Read stage status and the current checkpoint, without input content or paths."""
    run = _run(run_id)
    return {'run_id': run_id, 'status': run['status'], 'stage': run['stage'],
            'stages': [{key: row[key] for key in ('id', 'title', 'status')} for row in run['stages']]}


if __name__ == '__main__':
    mcp.run(transport='stdio')
