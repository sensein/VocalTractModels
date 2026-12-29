"""Serves the page on this computer only.   python3 serve.py [port]
A browser gives a page the microphone only over https or from localhost."""
import http.server, pathlib, sys, webbrowser
class H(http.server.SimpleHTTPRequestHandler):
    extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map, '.js': 'text/javascript', '.css': 'text/css', '.html': 'text/html'}
    def __init__(self, *a, **k): super().__init__(*a, directory=str(pathlib.Path(__file__).parent), **k)
    def end_headers(self): self.send_header('Cache-Control', 'no-store'); super().end_headers()
    def log_message(self, *a): pass
if __name__ == '__main__':
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765; url = f'http://localhost:{port}/'
    with http.server.ThreadingHTTPServer(('127.0.0.1', port), H) as s:
        print(f'Open {url} (Ctrl+C stops)'); webbrowser.open(url)
        try: s.serve_forever()
        except KeyboardInterrupt: pass
