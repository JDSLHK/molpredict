# -*- coding: utf-8 -*-
"""带断点续传的下载器：EBI 服务器会中途断连（IncompleteRead），
一次读到底基本不可能。用 Range 头分块续传。
"""
import sys, os, ssl, time, urllib.request, urllib.error
try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

CTX = ssl.create_default_context()


def fetch(url, dst, chunk=1 << 20, tries=40, verbose=True):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    have = os.path.getsize(dst) if os.path.exists(dst) else 0
    total = None
    for k in range(tries):
        req = urllib.request.Request(url)
        if have:
            req.add_header("Range", f"bytes={have}-")
        try:
            with urllib.request.urlopen(req, timeout=120, context=CTX) as r:
                if total is None:
                    cr = r.headers.get("Content-Range")
                    if cr and "/" in cr:
                        try:
                            total = int(cr.split("/")[-1])
                        except ValueError:
                            pass
                    elif r.headers.get("Content-Length"):
                        total = have + int(r.headers["Content-Length"])
                with open(dst, "ab" if have else "wb") as fp:
                    while True:
                        b = r.read(chunk)
                        if not b:
                            break
                        fp.write(b)
                        have += len(b)
                        if verbose and total:
                            print(f"\r   {have/1e6:7.2f} / {total/1e6:.2f} MB "
                                  f"({have/total*100:5.1f}%)", end="", flush=True)
        except Exception as e:
            if verbose:
                print(f"\r   中断（{type(e).__name__}），已下 {have/1e6:.2f} MB，续传 #{k+1}")
            time.sleep(1.0 + k * 0.3)
            continue
        # 正常读完
        if total is None or have >= total:
            if verbose:
                print()
            return have
        time.sleep(0.5)          # 服务器提前 EOF，也要续
    if verbose:
        print()
    return have


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("用法: python fetch_resume.py <url> <dst>")
        raise SystemExit(2)
    n = fetch(sys.argv[1], sys.argv[2])
    print(f"完成 {sys.argv[2]}  {n/1e6:.2f} MB")
