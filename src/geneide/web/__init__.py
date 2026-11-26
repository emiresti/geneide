"""GeneIDE Web Laboratory server and static assets."""

from __future__ import annotations

from .server import handle_api_get, handle_api_post, run_server

__all__ = ["handle_api_get", "handle_api_post", "run_server"]
