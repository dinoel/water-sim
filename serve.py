#!/usr/bin/env python3
"""
Local server for multi-threaded mode.

    python serve.py            # http://localhost:8000
    python serve.py 8080

Why it is needed. Threads share memory through a SharedArrayBuffer, and the
browser only hands one out to an "isolated" origin - a page that declares the
Cross-Origin-Opener-Policy and Cross-Origin-Embedder-Policy headers. Only a
server can set those; a file opened by double-clicking has none. So without
this script the simulator still runs, but on a single thread.
"""
import sys
import os
import http.server
import socketserver

PORT = int(sys.argv[1]) if len(sys.argv) > 1 else 8000


class Handler(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        # the whole point of this server
        self.send_header('Cross-Origin-Opener-Policy', 'same-origin')
        self.send_header('Cross-Origin-Embedder-Policy', 'require-corp')
        # edits to the js files should be picked up at once, with no manual cache flush
        self.send_header('Cache-Control', 'no-store')
        super().end_headers()

    def log_message(self, fmt, *args):
        if '404' in (fmt % args):
            super().log_message(fmt, *args)


class Server(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True


if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    with Server(('127.0.0.1', PORT), Handler) as httpd:
        print('Water simulator: http://localhost:%d' % PORT)
        print('Multi-threaded mode enabled (COOP/COEP are set).')
        print('Ctrl+C to stop.')
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print('\nstopped')
