"""Zero-dependency HTTP server and JSON API router for the GeneIDE Web Laboratory."""

from __future__ import annotations

import json
import mimetypes
import threading
import urllib.parse
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from .. import __version__
from ..diff import diff_compilations, scan_splice_critical_snps
from ..models import ExonAnnotation, GeneModel, get_gene, list_genes
from ..splicing import compile_transcript, parse_mutation

STATIC_DIR = Path(__file__).resolve().parent / "static"


def handle_api_get(path: str) -> tuple[int, dict[str, Any]]:
    """Pure, testable GET API router returning ``(http_status, json_body)``."""
    parsed = urllib.parse.urlparse(path)
    route = parsed.path.rstrip("/") or "/"

    if route == "/api/health":
        return 200, {"status": "ok", "service": "geneide", "version": __version__}

    if route == "/api/genes":
        genes = [g.to_dict(include_sequence=True) for g in list_genes()]
        return 200, {"genes": genes}

    if route.startswith("/api/genes/"):
        gene_id = route.split("/api/genes/", 1)[1]
        try:
            gene = get_gene(gene_id)
        except KeyError as exc:
            return 404, {"error": str(exc)}
        return 200, {"gene": gene.to_dict(include_sequence=True)}

    return 404, {"error": f"Unknown API endpoint: {route}"}


def _build_custom_gene(payload: dict[str, Any]) -> GeneModel:
    raw_seq = str(payload.get("sequence", "")).upper().replace("U", "T").strip()
    raw_seq = "".join(raw_seq.split())
    if len(raw_seq) < 30:
        raise ValueError("Custom sequence must be at least 30 nt long.")
    if any(ch not in "ACGT" for ch in raw_seq):
        raise ValueError("Custom sequence may only contain A, C, G, T (or U).")

    raw_exons = payload.get("exons")
    if not isinstance(raw_exons, list) or not raw_exons:
        raise ValueError("Custom gene requires a non-empty 'exons' list of [start, end] pairs.")

    exons: list[ExonAnnotation] = []
    prev_end = -1
    for idx, item in enumerate(raw_exons, start=1):
        if isinstance(item, dict):
            s = int(item["start"])
            e = int(item["end"])
            name = str(item.get("name", f"Exon {idx}"))
        elif isinstance(item, (list, tuple)) and len(item) == 2:
            s, e = int(item[0]), int(item[1])
            name = f"Exon {idx}"
        else:
            raise ValueError(f"Invalid exon specification at index {idx}: {item}")
        if s < 0 or e <= s or e > len(raw_seq) or s < prev_end:
            raise ValueError(f"Invalid or overlapping exon bounds [{s}, {e}) for length {len(raw_seq)}")
        exons.append(ExonAnnotation(idx, name, s, e))
        prev_end = e

    cds_start = int(payload.get("cds_start_mrna", 0))
    return GeneModel(
        id=str(payload.get("gene_id", "CUSTOM")).upper(),
        symbol=str(payload.get("gene_id", "CUSTOM")).upper(),
        name="Custom Pre-mRNA Sequence",
        name_tr="Özel Pre-mRNA Dizisi",
        chromosome="custom",
        transcript_id="custom",
        summary="User-supplied pre-mRNA model.",
        summary_tr="Kullanıcı tarafından sağlanan pre-mRNA modeli.",
        sequence=raw_seq,
        exons=tuple(exons),
        cds_start_mrna=max(0, cds_start),
    )


def handle_api_post(path: str, payload: Any) -> tuple[int, dict[str, Any]]:
    """Pure, testable POST API router returning ``(http_status, json_body)``."""
    parsed = urllib.parse.urlparse(path)
    route = parsed.path.rstrip("/") or "/"

    if not isinstance(payload, dict):
        return 400, {"error": "JSON request body must be an object."}

    if route == "/api/compile":
        try:
            if "sequence" in payload and payload.get("sequence"):
                gene = _build_custom_gene(payload)
            else:
                gene_id = payload.get("gene") or payload.get("gene_id")
                if not gene_id:
                    return 400, {"error": "Missing required field 'gene'."}
                gene = get_gene(str(gene_id))

            mutations = []
            preset_obj = None
            preset_id = payload.get("preset")
            if preset_id:
                preset_obj = gene.get_preset(str(preset_id))
                mutations.extend(
                    parse_mutation(m, ref_seq=gene.sequence) for m in preset_obj.mutations
                )

            raw_muts = payload.get("mutations")
            if raw_muts is not None:
                if not isinstance(raw_muts, list):
                    return 400, {"error": "'mutations' must be a list."}
                mutations.extend(
                    parse_mutation(m, ref_seq=gene.sequence) for m in raw_muts
                )

            wt = compile_transcript(gene)
            mut = compile_transcript(gene, mutations, wt_baseline=wt)
            diff = diff_compilations(wt, mut)
            return 200, {
                "gene": gene.to_dict(include_sequence=True),
                "preset": preset_obj.to_dict() if preset_obj else None,
                "wt": wt.to_dict(include_sequences=True),
                "mutant": mut.to_dict(include_sequences=True),
                "diff": diff.to_dict(),
            }
        except (KeyError, ValueError, TypeError) as exc:
            return 400, {"error": str(exc)}

    if route == "/api/scan":
        try:
            gene_id = payload.get("gene") or payload.get("gene_id")
            if not gene_id:
                return 400, {"error": "Missing required field 'gene'."}
            gene = get_gene(str(gene_id))
            mode = str(payload.get("mode", "splice"))
            top_n = int(payload.get("top", 25))
            if top_n < 1 or top_n > 200:
                raise ValueError("'top' must be between 1 and 200.")
            report = scan_splice_critical_snps(gene, mode=mode, top_n=top_n)
            return 200, report.to_dict()
        except (KeyError, ValueError, TypeError) as exc:
            return 400, {"error": str(exc)}

    return 404, {"error": f"Unknown API endpoint: {route}"}


class GeneIDERequestHandler(BaseHTTPRequestHandler):
    """HTTP handler serving GeneIDE static assets and JSON API endpoints."""

    server_version = f"GeneIDE/{__version__}"

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
        return

    def _send_json(self, status: int, data: dict[str, Any]) -> None:
        raw = json.dumps(data, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(raw)

    def _serve_static(self, rel_path: str) -> None:
        clean = rel_path.lstrip("/") or "index.html"
        target = (STATIC_DIR / clean).resolve()
        if not str(target).startswith(str(STATIC_DIR.resolve())) or not target.is_file():
            self._send_json(HTTPStatus.NOT_FOUND, {"error": "File not found."})
            return
        mime, _ = mimetypes.guess_type(str(target))
        content = target.read_bytes()
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", f"{mime or 'application/octet-stream'}; charset=utf-8")
        self.send_header("Content-Length", str(len(content)))
        self.end_headers()
        self.wfile.write(content)

    def do_GET(self) -> None:  # noqa: N802
        if self.path.startswith("/api/"):
            status, body = handle_api_get(self.path)
            self._send_json(status, body)
            return
        parsed = urllib.parse.urlparse(self.path)
        self._serve_static(parsed.path)

    def do_POST(self) -> None:  # noqa: N802
        if not self.path.startswith("/api/"):
            self._send_json(HTTPStatus.NOT_FOUND, {"error": "Endpoint not found."})
            return
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Invalid Content-Length."})
            return
        if length > 2_000_000:
            self._send_json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "Payload too large."})
            return
        raw_body = self.rfile.read(length)
        try:
            payload = json.loads(raw_body.decode("utf-8")) if raw_body else {}
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": f"Invalid JSON: {exc}"})
            return
        status, body = handle_api_post(self.path, payload)
        self._send_json(status, body)


def run_server(host: str = "127.0.0.1", port: int = 8765, open_browser: bool = True) -> None:
    """Start the interactive GeneIDE Web Laboratory server."""
    httpd = ThreadingHTTPServer((host, port), GeneIDERequestHandler)
    url = f"http://{host}:{port}/"
    print(f"GeneIDE Web Laboratory v{__version__} running at {url}")
    print("Press Ctrl+C to stop.")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down GeneIDE server.")
    finally:
        httpd.server_close()
