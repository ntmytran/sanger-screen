#!/usr/bin/env python3
"""
Desktop launcher for the Sanger clone screen.

Frozen by PyInstaller into a double-clickable application that carries its own
Python, so nothing has to be installed and no terminal is involved. It starts
the local server, then shows the tool in a native window if one is available
and falls back to the default browser if not.
"""

import importlib.util
import os
import socket
import sys
import threading
import time
import traceback
import webbrowser

HERE = getattr(sys, "_MEIPASS", None) or \
    os.path.dirname(os.path.abspath(__file__))
WEB = os.path.join(HERE, "20261202_sanger_screen_web.py")
LOGFILE = os.path.join(os.path.expanduser("~"), "sanger_screen_error_log.txt")


def complain(title, body):
    """Say something went wrong, even with no console to print to."""
    try:
        with open(LOGFILE, "w") as fh:
            fh.write(f"{title}\n\n{body}\n")
    except OSError:
        pass
    print(f"{title}\n\n{body}", file=sys.stderr)
    try:                                   # a dialog, if any toolkit is here
        import tkinter
        from tkinter import messagebox
        root = tkinter.Tk()
        root.withdraw()
        messagebox.showerror(title, f"{body}\n\nDetails saved to:\n{LOGFILE}")
        root.destroy()
    except Exception:
        pass


def free_port(host="127.0.0.1", first=8711):
    for p in range(first, first + 40):
        with socket.socket() as s:
            try:
                s.bind((host, p))
                return p
            except OSError:
                continue
    return first


def wait_until_up(url, seconds=25):
    import urllib.error
    import urllib.request
    deadline = time.time() + seconds
    while time.time() < deadline:
        try:
            urllib.request.urlopen(url, timeout=1)
            return True
        except urllib.error.HTTPError:
            return True                    # answering, even if not with 200
        except Exception:
            time.sleep(0.25)
    return False


def main():
    if not os.path.exists(WEB):
        complain("Sanger clone screen could not start",
                 f"The application is incomplete: {WEB} is missing.")
        return 1
    spec = importlib.util.spec_from_file_location("sanger_web", WEB)
    web = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(web)

    port = free_port()
    url = f"http://127.0.0.1:{port}"

    def serve():
        try:
            web.app.run(host="127.0.0.1", port=port, debug=False,
                        threaded=True, use_reloader=False)
        except Exception:
            complain("Sanger clone screen stopped unexpectedly",
                     traceback.format_exc())

    threading.Thread(target=serve, daemon=True).start()
    if not wait_until_up(url):
        complain("Sanger clone screen could not start",
                 "The local server did not come up within 25 seconds.")
        return 1

    # A native window if the platform offers one; the browser otherwise. Both
    # show the same page, so the fallback costs the user nothing.
    try:
        import webview                     # pywebview, if it was bundled
        window = webview.create_window("Sanger clone screen", url,
                                       width=1180, height=860)
        webview.start()                    # returns when the window is closed
        return 0
    except Exception:
        pass

    webbrowser.open(url)
    print("=" * 58)
    print("  Sanger clone screen is running.")
    print(f"  If no window opened, go to:  {url}")
    print("=" * 58)

    # A small control window, so there is something to close. Without it a
    # windowed build would leave no way to stop the app but Task Manager.
    try:
        import tkinter as tk
        root = tk.Tk()
        root.title("Sanger clone screen")
        root.geometry("430x210")
        tk.Label(root, text="Sanger clone screen is running",
                 font=("Helvetica", 15, "bold")).pack(pady=(22, 6))
        tk.Label(root, text="The tool is open in your web browser.\n"
                            "If it did not open, go to:").pack()
        entry = tk.Entry(root, justify="center", width=30)
        entry.insert(0, url)
        entry.configure(state="readonly")
        entry.pack(pady=5)
        tk.Button(root, text="Open in browser",
                  command=lambda: webbrowser.open(url)).pack(pady=(4, 2))
        tk.Button(root, text="Quit", width=12,
                  command=root.destroy).pack(pady=(2, 10))
        root.mainloop()
        return 0
    except Exception:
        pass

    try:
        while True:                        # no toolkit: just stay alive
            time.sleep(3600)
    except KeyboardInterrupt:
        return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception:
        complain("Sanger clone screen crashed", traceback.format_exc())
        sys.exit(1)
