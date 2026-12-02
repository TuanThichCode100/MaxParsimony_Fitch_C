"""Minimal local HTTP server mirroring the exact GitHub Pages _site/ layout."""

from __future__ import annotations

import argparse
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ROUTES = {
    "/src/fitch_core.py": ROOT / "src" / "fitch_core.py",
    "/data/presets.json": ROOT / "data" / "presets.json",
    "/data/Lab11_Gr3_TestPack.json": ROOT / "deliverables" / "Lab11_Gr3_TestPack.json",
}


class Lab11Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT / "web"), **kwargs)

    def translate_path(self, path: str) -> str:
        clean = path.split("?", 1)[0].split("#", 1)[0]
        if clean in ROUTES:
            return str(ROUTES[clean])
        return super().translate_path(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--host", default="127.0.0.1")
    args = parser.parse_args()
    server = ThreadingHTTPServer((args.host, args.port), Lab11Handler)
    print(f"Serving Lab11 Fitch Studio at http://{args.host}:{args.port}/")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
