# -*- coding: utf-8 -*-
"""把发布包传到 GitHub Release。

为什么要单独一个脚本，而不是一行 curl
====================================
这台机器的网络在**持续写入大块数据**时会 RST（`ssl.SSLEOFError: EOF
occurred in violation of protocol`）。实测 44.6 MB 一次性 sendall 出去，
大约传到 10~15 MB 就断。git push 断在 send-pack 阶段是同一个原因。

对策不是"多试几次"，而是**把块改小**：每次只 send 64 KB，写一块
flush 一次，让 TCP 窗口有机会喘气。同样 44.6 MB，64 KB 分块能传完，
1 MB 分块不能。

用法
====
    python _upload_asset.py --md5                  # 生成 MD5.txt
    python _upload_asset.py <release_id> <文件>     # 上传单个文件

⚠️ 上传失败会在 release 上留一个 `state=starter` 的空壳 asset，
   重传前要先删掉，否则同名会 422。本脚本自动处理这一步。
"""
import http.client
import json
import os
import ssl
import subprocess
import sys
import time

REPO = "JDSLHK/molpredict"

# 分块大小。64 KB 是实测能稳定传完的档位，不要改成 1 MB。
CHUNK = 64 * 1024
# 单次尝试失败后重试几次
RETRIES = 3


def get_token() -> str:
    """取 GitHub token。两条路，先走不弹窗的。

    ① Windows 凭据管理器（pywin32 直接读，不弹窗）
       条目名是 `git:https://github.com`，用户名 JDSLHK。
    ② 退回 `git credential fill`
       注意：凭据助手是 `manager`（GCM），它在新开进程里会弹 GUI 窗口
       要授权。在非交互环境（脚本、CI、自动化）里会一直卡着等到超时，
       所以只当兜底，且必须带超时。

    2026-12-29 补：之前只走 ②，在自动化里连查个 release 列表都卡死三分钟。
    """
    try:
        import win32cred
        for target in ("git:https://github.com",
                       "git:https://x-access-token@github.com"):
            try:
                c = win32cred.CredRead(target, win32cred.CRED_TYPE_GENERIC)
            except Exception:
                continue
            blob = c["CredentialBlob"]
            if isinstance(blob, bytes):
                try:
                    pw = blob.decode("utf-16-le")
                except UnicodeDecodeError:
                    pw = blob.decode("utf-8", "replace")
            else:
                pw = blob
            pw = (pw or "").strip()
            if pw:
                return pw
    except ImportError:
        pass

    try:
        out = subprocess.run(
            ["git", "credential", "fill"],
            input="protocol=https\nhost=github.com\n\n",
            capture_output=True, text=True, check=True, timeout=20,
        ).stdout
    except (subprocess.SubprocessError, OSError) as e:
        raise SystemExit(
            f"取不到 token：{type(e).__name__}: {e}\n"
            "装 pywin32（pip install pywin32）让它直接读凭据管理器，"
            "或设 GH_TOKEN 环境变量。")
    for line in out.splitlines():
        if line.startswith("password="):
            return line.split("=", 1)[1].strip()
    raise SystemExit("凭据里没找到 github.com 的密码")


def api(token: str, method: str, path: str, body: bytes | None = None):
    conn = http.client.HTTPSConnection("api.github.com", timeout=60)
    conn.request(method, path, body=body, headers={
        "Authorization": f"token {token}",
        "Accept": "application/vnd.github+json",
        "Content-Type": "application/json",
    })
    r = conn.getresponse()
    data = r.read()
    conn.close()
    return r.status, data


def list_assets(token: str, rel_id: int) -> list:
    st, data = api(token, "GET", f"/repos/{REPO}/releases/{rel_id}/assets")
    return json.loads(data) if st == 200 else []


def drop_starters(token: str, rel_id: int, name: str) -> None:
    """删掉同名且 state=starter 的空壳（上次传一半留下的）。"""
    for a in list_assets(token, rel_id):
        if a["name"] == name and a.get("state") == "starter":
            st, _ = api(token, "DELETE",
                        f"/repos/{REPO}/releases/assets/{a['id']}")
            print(f"  删掉上次留下的空壳 asset（id={a['id']}）HTTP {st}")


def upload_once(token: str, rel_id: int, path: str) -> bool:
    name = os.path.basename(path)
    size = os.path.getsize(path)

    # 整段上传必须走 uploads.github.com，且 Content-Length 要精确
    conn = http.client.HTTPSConnection(
        "uploads.github.com", timeout=900,
        context=ssl.create_default_context())
    conn.putrequest("POST",
                    f"/repos/{REPO}/releases/{rel_id}/assets"
                    f"?name={name}")
    conn.putheader("Authorization", f"token {token}")
    conn.putheader("Accept", "application/vnd.github+json")
    conn.putheader("Content-Type", "application/octet-stream")
    conn.putheader("Content-Length", str(size))
    conn.endheaders()

    sent = 0
    last_pct = -1
    with open(path, "rb") as f:
        while True:
            chunk = f.read(CHUNK)
            if not chunk:
                break
            conn.send(chunk)
            sent += len(chunk)
            pct = sent * 100 // size
            if pct >= last_pct + 10:
                last_pct = pct
                print(f"  {pct:3d}%  {sent/1e6:5.1f} / {size/1e6:.1f} MB",
                      flush=True)

    r = conn.getresponse()
    body = r.read()
    conn.close()

    if r.status in (200, 201):
        d = json.loads(body)
        print(f"  HTTP {r.status}  服务器登记 {d['size']} 字节")
        print(f"  {d['browser_download_url']}")
        return True

    print(f"  HTTP {r.status}")
    print("  " + body.decode("utf-8", "replace")[:600])
    return False


def make_md5(zip_path: str = None) -> int:
    """生成 MD5.txt，格式跟历史版本一致（md5sum 的 `*` 二进制模式）。

    两行：发布 zip + 里面的 exe。以前几个版本都这么发，保持一致。

    ⚠️ exe 的 MD5 必须**从 zip 里读**，不能从 dist/ 目录读（2026-12-29 踩到）
    -------------------------------------------------------------------
    原来这里读 `dist/MolPredict/MolPredict.exe`。但 dist/ 是上一版留下的
    目录，本次构建打在 dist_new/ —— 结果 MD5.txt 会写着新 zip + 旧 exe，
    两个哈希对不上，用户按 MD5.txt 校验反而以为包坏了。

    从 zip 里解出那一个 exe 再算，天然对齐：MD5.txt 描述的永远是包里
    真实装的东西，不受 dist/ 是否过期影响。
    """
    import glob
    import hashlib
    import zipfile

    if zip_path is None:
        cands = sorted(glob.glob("MolPredict-v*-win64.zip"),
                       key=os.path.getmtime)
        if not cands:
            print("当前目录没有 MolPredict-v*-win64.zip")
            return 2
        zip_path = cands[-1]

    def md5_file(p):
        h = hashlib.md5()
        with open(p, "rb") as f:
            for c in iter(lambda: f.read(1 << 20), b""):
                h.update(c)
        return h.hexdigest()

    lines = [f"{md5_file(zip_path)} *{os.path.basename(zip_path)}"]

    # 从 zip 里取 exe：只读那一个成员，不落盘
    try:
        with zipfile.ZipFile(zip_path) as z:
            names = [n for n in z.namelist()
                     if n.count("/") == 1 and n.endswith("/MolPredict.exe")]
            if names:
                h = hashlib.md5()
                with z.open(names[0]) as f:
                    for c in iter(lambda: f.read(1 << 20), b""):
                        h.update(c)
                lines.append(f"{h.hexdigest()} *{names[0]}")
            else:
                print(f"  ⚠️ {os.path.basename(zip_path)} 里没找到 "
                      f"MolPredict/MolPredict.exe，只写 zip 那行")
    except zipfile.BadZipFile:
        print(f"  ⚠️ {zip_path} 不是有效 zip，只写 zip 那行")
    # 用 \n 而不是 Windows 的 \r\n：md5sum -c 在 Linux/macOS 上
    # 遇到 \r 会当成文件名的一部分，报「找不到文件」。
    with open("MD5.txt", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("已写 MD5.txt：")
    for l in lines:
        print("  " + l)
    return 0


def main(argv) -> int:
    if len(argv) == 2 and argv[1] == "--md5":
        return make_md5()
    if len(argv) < 3:
        print("用法: python _upload_asset.py --md5")
        print("      python _upload_asset.py <release_id> <文件>")
        return 2
    rel_id = int(argv[1])
    path = argv[2]
    if not os.path.isfile(path):
        print(f"文件不存在：{path}")
        return 2

    token = get_token()
    name = os.path.basename(path)
    print(f"上传 {name}  {os.path.getsize(path)/1e6:.1f} MB"
          f"（{CHUNK // 1024} KB 分块）")

    # 已经传成功的不用再传
    for a in list_assets(token, rel_id):
        if a["name"] == name and a.get("state") == "uploaded" \
                and a["size"] == os.path.getsize(path):
            print(f"  已经在了（{a['size']} 字节），跳过")
            return 0

    for k in range(RETRIES):
        if k:
            print(f"  第 {k + 1} 次重试…")
            time.sleep(3 * k)
        # 每次尝试前先清空壳，否则同名会 422
        drop_starters(token, rel_id, name)
        try:
            if upload_once(token, rel_id, path):
                return 0
        except Exception as e:
            print(f"  断开：{type(e).__name__}: {e}")
            time.sleep(2)

    print("三次都没成功。先删空壳再重跑本脚本。")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
