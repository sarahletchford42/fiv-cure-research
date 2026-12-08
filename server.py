#!/usr/bin/env python3
"""Serve the journal on Railway. Files only, no directory listings."""

import os
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

ROOT = os.path.dirname(os.path.abspath(__file__))


class JournalHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=ROOT, **kwargs)

    def do_GET(self):
        if self._blocked():
            self.send_error(404)
            return
        super().do_GET()

    def do_HEAD(self):
        if self._blocked():
            self.send_error(404)
            return
        super().do_HEAD()

    def _blocked(self):
        path = self.path.split("?", 1)[0].split("#", 1)[0]
        parts = [part for part in path.split("/") if part not in ("", ".")]
        return any(part.startswith(".") for part in parts)

    def list_directory(self, path):
        self.send_error(404)
        return None


def main():
    port = int(os.environ.get("PORT", "8080"))
    server = ThreadingHTTPServer(("0.0.0.0", port), JournalHandler)
    print(f"journal listening on {port}", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()
